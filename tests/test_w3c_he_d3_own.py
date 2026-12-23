"""W3c run 20: psi's own D3 of P_L3 for two electrons by finite parts (helium/checks/w3c/he_d3_own.py). NOTES.md
section 30. About 40 s alone, most of it the omega_psi 5 build and quadrature."""
import math
import os
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np
import pytest

pytestmark = pytest.mark.slow

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "wavefunctions")))

import he_d3_own as m  # noqa: E402


@pytest.fixture(autouse=True)
def _restore_mp_dps():
    """These modules raise mpmath's precision; later tests in the same process must not inherit it (the cause of
    the CI failure fixed in cdeda00)."""
    old = mp.mp.dps
    yield
    mp.mp.dps = old


def test_laurent_tails_against_direct_values():
    """exp_tail and ms_tail (the remainders after the subtracted Laurent terms) against direct high-precision sums."""
    mp.mp.dps = 50
    for x in (1e-3, 0.3, 0.9, 1.5, 7.0):
        for a in (0, 1, 2, 3):
            ref = mp.exp(-mp.mpf(x)) - sum((-mp.mpf(x)) ** i / mp.factorial(i) for i in range(a + 1))
            assert abs(m.exp_tail(np.array([x]), a)[0] - float(ref)) <= 1e-15 * max(1.0, abs(float(ref))) + 1e-300
    for n in (-6, -3, -1, 0, 1, 2, 5):
        for t in (1e-3, 0.1, 0.2, 0.4, 0.8):
            for J in (0, 1, 2, 3):
                tt = mp.mpf(t)
                full = mp.atanh(tt) / tt if n == 0 else ((1 + tt) ** n - (1 - tt) ** n) / (2 * tt * n)
                ref = full - sum(m.mu(n, k) * tt ** (2 * k) for k in range(J // 2 + 1))
                got = m.ms_tail(n, np.array([t]), J)[0]
                assert abs(got - float(ref)) <= 1e-13 * max(1e-3, abs(float(ref))), (n, t, J, got, ref)


def test_product_state_gives_the_one_electron_sums():
    """1s(r1) 2s(r2), Z = 1, no e-e term: A3, B3, C3, D3 equal the exact sums of the one-electron constants."""
    res, exact = m.product_case(verbose=False)
    for g in ("grid 0", "grid 1"):
        o = res[g]
        for key in ("A3", "B3", "C3", "D3"):
            assert abs(o[key] - exact[key]) < 1e-11, (g, key, o[key], exact[key])
        assert abs(o["X part (FP, P1, Lam)"][2] / o["Y part (FP, P1, Lam)"][2] - 4.0) < 1e-12
        assert abs(o["X part (FP, P1, Lam)"][1] / o["Y part (FP, P1, Lam)"][1] - 6.0) < 1e-12


def test_helium_omega3_structure():
    """On the smallest 2³S trial function: no pole beyond 1/eps survives, the two halves agree, the finite part is the
    same on both grids, and the convergent A3 has no pole."""
    mp.mp.dps = m.hp.DPS
    basis, xs, E = m.hp.solve_psi(3)
    psi, _, _, _ = m.hp.psi_functions(basis, xs)
    res = m.constants(psi, Fraction(mp.nstr(E, 60)), 2, verbose=False)
    g0, g1 = res["grid 0"], res["grid 1"]
    for g in (g0, g1):
        assert all(abs(v) < 1e-8 for v in g["poles eps^-o, o >= 2"].values()), g["poles eps^-o, o >= 2"]
        assert all(abs(v) < 1e-9 for v in g["A3 poles"].values()), g["A3 poles"]
        assert abs(g["halves"][0] - g["halves"][1]) < 1e-6 * abs(g["halves"][0])
    assert abs(g0["FP/N"] - g1["FP/N"]) < 1e-4
    assert abs(g0["D3"] - g1["D3"]) < 1e-4
    assert abs(g0["A3"] - g1["A3"]) < 1e-10


def test_helium_omega5_a3_and_poles():
    """omega_psi 5: A3(psi) equals run 18's he_a3_own.py value (H3's 3-D rule, another route) and the 1/eps and ln eps
    coefficients equal the cusp formula to the cusp error's size."""
    mp.mp.dps = m.hp.DPS
    basis, xs, E = m.hp.solve_psi(5)
    psi, _, _, _ = m.hp.psi_functions(basis, xs)
    res = m.constants(psi, Fraction(mp.nstr(E, 60)), 2, grids=(m.GRIDS[0],), verbose=False)
    g = res["grid 0"]
    assert abs(g["A3"] - (-49.774771862373)) < 1e-8
    S = g["cusp S"]
    assert abs(g["P1 (eps^-1)"] / (2.8 * S) - 1) < 3e-4
    assert abs(g["Lam (ln eps)"] / (8 * S) - 1) < 3e-4
    assert math.isfinite(g["D3"])


def test_part_constants_on_s_states_keep_the_one_electron_ratios():
    """hyd_s_pl3_parts: on s states the l = 2 and l = 1 parts' poles stand in the ratios 6 (1/eps) and 4 (ln eps), the
    parts add up to section 29's sums, and the per-part constants average back to kappa and 5 sqrt2/7."""
    import hyd_s_pl3 as S
    import hyd_s_pl3_parts as HP
    mp.mp.dps = 60
    for name in ("1s", "2s"):
        c = HP.part_constants(name)
        assert abs(c["X"]["P1"] / c["Y"]["P1"] - 6) < mp.mpf(10) ** -40
        assert abs(c["X"]["Lam"] / c["Y"]["Lam"] - 4) < mp.mpf(10) ** -40
        tot = S.own_d3_parts(name)
        assert abs(c["X"]["FP"] + c["Y"]["FP"] - mp.mpf(S.sp.N(tot["FP2"], 50))) < mp.mpf(10) ** -40
        assert abs(c["X"]["Lam"] + c["Y"]["Lam"] - mp.mpf(S.sp.N(tot["Lam2"], 50))) < mp.mpf(10) ** -40
    assert abs((4 * m.KAPPA_X + m.KAPPA_Y) / 5 - m.KAPPA) < 1e-15
    assert abs((6 * m.CB_X + m.CB_Y) / 7 - 5 * math.sqrt(2) / 7) < 1e-15
