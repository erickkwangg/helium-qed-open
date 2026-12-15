"""N6 part 1 (exploratory, D-010): the spectral decomposition of the retardation energy beyond alpha^7.

Checks the committed numbers of helium/derivation/n6/n6_spectral.json and recomputes a few of them.
"""
import importlib.util
import json
import os

import mpmath as mp
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
N6 = os.path.join(ROOT, "helium", "derivation", "n6")


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("n6_spectral", os.path.join(N6, "n6_spectral.py"))
    m = importlib.util.module_from_spec(spec)
    old = mp.mp.dps
    spec.loader.exec_module(m)
    yield m
    mp.mp.dps = old       # do not leak a changed global precision into other test files


@pytest.fixture(scope="module")
def res():
    return json.load(open(os.path.join(N6, "n6_spectral.json")))


def test_closed_form_and_series(mod):
    """rho(x) from the closed form agrees with direct quadrature of N1's kernel and with its own small-x series."""
    old = mp.mp.dps
    try:
        mp.mp.dps = 30
        x = mp.mpf("0.37")

        def b(u):
            with mp.workdps(60):
                return +(mp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3)

        direct = mp.quad(lambda t: b(x * t) / (t**2 * (1 + t**2)), [0, mp.mpf(1) / 10, 1, 1 / x, 10, 100, 1000, mp.inf])
        g = -direct / x**5
        assert abs(g - mod.subtraction(x) - mod.rho(x)) < mp.mpf(10)**-20
        xs = mp.mpf(10)**-6
        series = -2 * mp.pi / 3 * xs + xs**2 * (-mp.mpf(92) / 105 * (mp.log(2 * xs) + mp.euler) + mp.mpf(17662) / 11025)
        assert abs(mod.rho(xs) / series - 1) < mp.mpf(10)**-9
        # far zone: g -> (11/4)/x^4 (Kelsey-Spruch per oscillator)
        xl = mp.mpf(10)**4
        assert abs((mod.rho(xl) + mod.subtraction(xl)) * xl**4 / (mp.mpf(11) / 4) - 1) < mp.mpf(10)**-3
    finally:
        mp.mp.dps = old


def test_rebuild_of_n1_function(mod, res):
    """The per-oscillator sum reproduces N1's T - Phi7 on its grid, and P-054(d)'s T(0.0823)."""
    for row in res["B_rebuild"]["grid_comparison"]:
        assert abs(float(row["rel_diff"])) < 1e-12
    assert abs(float(res["B_rebuild"]["T_at_0.0823"]) - (-5.949944761)) < 1e-8
    old = mp.mp.dps
    try:
        mp.mp.dps = 25
        s = mp.mpf("0.1")
        h = lambda w: w**2 * mod.rho(w * s)
        rem = 3 * mp.pi / 4 * (mod.disc_sum(h) + mod.cont_int(h))
        grid = {r["k"]: r for r in json.load(open(os.path.join(ROOT, "helium", "derivation", "n1", "n1_tgrid.json")))["grid"]}
        assert abs(rem - mp.mpf(grid[-8]["remainder_total"])) < mp.mpf(10)**-10
    finally:
        mp.mp.dps = old


def test_halfpower_from_tail(res):
    a_c = float(res["C_halfpower"]["a_c"])
    exact = float(-848 * mp.sqrt(2) * mp.pi**1.5 / 231)
    assert abs(a_c / exact - 1) < 1e-9


def test_state_averages_and_split(res):
    """The n = 2 totals equal N1c's (P-055), and the split by excitation energy adds up."""
    d = res["D_split"]
    assert abs(d["2^3S_omega10"]["remainder_alpha7m"] - (-3.646487)) < 5e-6
    assert abs(d["2^3P_omega10"]["remainder_alpha7m"] - (-3.402550)) < 5e-6
    for key in ("2^3S_omega10", "2^3P_omega10"):
        r = d[key]
        assert abs(sum(r["by_x_band_alpha7m"].values()) / r["remainder_alpha7m"] - 1) < 1e-9
        assert abs(sum(r["by_region_r2_lt2_2to4_gt4"]) / r["remainder_alpha7m"] - 1) < 1e-9
        cum = r["cumulative_share_below_w"]
        # bound core excitations carry about 0.3%, excitations below 5 Z^2 hartree under 8%
        assert 0.002 < cum["0.5"] < 0.004
        assert 0.07 < cum["5"] < 0.08
        # more than half of the remainder is the alpha^7 content of excitations above 10 c/r2
        assert 0.55 < r["by_x_band_alpha7m"]["10-inf"] / r["remainder_alpha7m"] < 0.60
        assert r["sized_nonlocal_correction_alpha7m"] < 0.01


def test_2s_core_stress_test(mod, res):
    rows = {r["s"]: r for r in res["E_2s_core"]["rows"]}
    for sv in ("0.03", "0.06", "0.1"):
        assert 0.985 < float(rows[sv]["ratio"]) < 0.992
    old = mp.mp.dps
    try:
        mp.mp.dps = 25
        b, c = mod.sum_2s(lambda w: mp.mpf(1))
        assert abs(b + c - 1) < mp.mpf(10)**-15          # 2s oscillator strengths: S(0) = 1
        b, c = mod.sum_2s(lambda w: w**2)
        assert abs(b + c - mp.mpf(1) / 6) < mp.mpf(10)**-15
    finally:
        mp.mp.dps = old


def test_sizes_script():
    """n6_sizes.py: the exact penetration shift of the 1s level and the two sizes quoted in NOTES section 6."""
    import subprocess
    import sys

    out = subprocess.run([sys.executable, os.path.join(N6, "n6_sizes.py")], capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    assert "all checks passed" in out.stdout
    assert out.stdout == open(os.path.join(N6, "n6_sizes_output.txt")).read()
    # independent recomputation of the two numbers at r2 = 1 a.u., Z = 2
    pen = -mp.exp(-4) * 3
    pol = -mp.mpf(9) / (4 * 16)
    assert abs(pen + mp.mpf("0.05495")) < 1e-5 and abs(pol + mp.mpf("0.140625")) < 1e-12
    assert "-0.05495" in out.stdout and "-0.14062" in out.stdout
