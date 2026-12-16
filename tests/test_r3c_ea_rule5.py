"""R3c (blind checker), run 7: tests of helium/checks/r3c/ea_rule5.py (rule EA-5, NOTES.md 4q) on made-up points.

The points imitate the shape of the real ones (no real point is used): the choice of m*, the fallback for the degree
step, the guards, the power-law tail and the formula for V and u.
"""
import math
import os
import sys

import mpmath
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ea_rule5 as r5  # noqa: E402

E4 = -2.16447799
BASE = -17.18


def made_up(noise13=1e-9, noiseG13=1e-9, ratio=0.8, depth_ratio=0.25):
    """Response steps t_m = -1e-5 ratio^(m - 11) at D4; depth steps -3e-3 depth_ratio^(k - 1)."""
    P = {"first": (E4 + 1e-8, 0.0)}
    F = {8: BASE}
    for m in range(9, 14):
        F[m] = F[m - 1] - 1e-5 * ratio ** (m - 11)
    for m in range(8, 14):
        P[f"F{m}"] = (F[m], 1e-10)
    P["F13"] = (F[13], noise13)
    dsteps = {k: -3e-3 * depth_ratio ** (k - 1) for k in range(1, 6)}
    for m in (12, 13):
        D4 = F[m]
        D0 = D4 - sum(dsteps[k] for k in range(1, 5))
        vals = {0: D0}
        for k in range(1, 6):
            vals[k] = vals[k - 1] + dsteps[k]
        for k in (0, 1, 2, 3, 5):
            P[f"F{m}_D{k}"] = (vals[k] + (2e-6 if m == 13 else 0.0) * (k == 0), 1e-10)
        P[f"G{m}"] = (F[m] - 8e-6, noiseG13 if m == 13 else 1e-10)
    P["F10_D0"] = (F[10] - sum(dsteps[k] for k in range(1, 5)), 1e-10)
    A = BASE + 1.0
    fixed = {"A": (A, 4e-11), "B": (A + 2e-12, 4e-11), "C": (A - 1e-5, 4e-11),
             "S12_R10": (A - 4e-6, 1e-10), "S14_R10": (A - 5.2e-6, 4e-11)}
    return P, fixed, F, dsteps


def test_power_tail_matches_direct_sum():
    t, r, m = -1e-5, 0.7, 13
    T, q = r5.power_tail(t, r, m)
    assert q == pytest.approx(math.log(r) / math.log(12 / 13))
    direct = sum(t * (m / k) ** q for k in range(m + 1, 200000))
    assert T == pytest.approx(direct, rel=1e-3)


def test_value_at_m13():
    P, fixed, F, ds = made_up()
    res = r5.apply(P, fixed)
    assert res["outcome"] == "value", res
    assert res["m*"] == 13
    t = F[13] - F[12]
    r = t / (F[12] - F[11])
    assert r == pytest.approx(0.8)
    T_geo = t * r / (1 - r)
    T_pow, _ = r5.power_tail(t, r, 13)
    assert abs(T_pow) > abs(T_geo)          # a power law with the same last ratio has the longer tail
    assert res["T_resp"] == pytest.approx(T_pow)
    d5, rd = ds[5], 0.25
    T_d = d5 * rd / (1 - rd)
    s1, s2 = -4e-6, -1.2e-6
    rp = s2 / s1
    T_psi = s2 * rp / (1 - rp)
    dg = -8e-6
    base = P["F13_D5"][0]
    assert res["V"] == pytest.approx(base + dg + T_pow + T_d + T_psi, abs=1e-12)
    X5 = 2e-6 * -1          # F13_D0 raised by 2e-6 lowers the deep part at m = 13 by 2e-6
    assert res["X5"] == pytest.approx(X5, abs=1e-12)
    u = (2 * abs(t) + abs(T_pow)) + (2 * abs(d5) + abs(T_d)) + (2 * abs(s2) + abs(T_psi)) + 2 * abs(dg) \
        + 2e-12 + abs(X5) + 1e-9
    assert res["u"] == pytest.approx(u, rel=1e-9)


def test_noisy_F13_moves_the_series_end_to_12():
    P, fixed, F, _ = made_up(noise13=1e-6)
    res = r5.apply(P, fixed)
    assert res["m*"] == 12
    assert res["outcome"] == "value", res
    t = F[12] - F[11]
    assert res["T_resp"] == pytest.approx(r5.power_tail(t, 0.8, 12)[0])
    assert res["base F(m*; 8; D5)"] == P["F12_D5"][0]


def test_noisy_degree_point_falls_back_to_ea3_and_counts_X5_twice():
    P, fixed, _, _ = made_up(noiseG13=1e-6)
    res = r5.apply(P, fixed)
    assert res["outcome"] == "value", res
    assert res["dg"] == pytest.approx(-1e-5)
    assert res["u parts"]["additivity |X5|"] == pytest.approx(2 * abs(res["X5"]))


def test_slow_last_ratio_gives_no_value():
    # r = 0.93 > 12/13: the power-law tail would not converge
    P, fixed, _, _ = made_up(ratio=0.93)
    res = r5.apply(P, fixed)
    assert res["outcome"].startswith("no value") and not res["guards"]["G5 response"]


def test_rising_step_gives_no_value():
    P, fixed, _, _ = made_up()
    P["F11"] = (P["F10"][0] + 1e-8, 1e-10)
    res = r5.apply(P, fixed)
    assert not res["guards"]["G3 monotone"]
    assert res["outcome"].startswith("no value")


def test_depth_ratio_change_gives_no_value():
    P, fixed, _, _ = made_up()
    # make the last depth step at m* = 13 much larger than a quarter of the one before
    v, n = P["F13_D5"]
    P["F13_D5"] = (v - 3e-3 * 0.25 ** 4 * 0.5, n)
    res = r5.apply(P, fixed)
    assert not res["guards"]["G4 depth"]


def test_missing_point():
    P, fixed, _, _ = made_up()
    del P["G12"]
    res = r5.apply(P, fixed)
    assert res["outcome"] == "no value: a point is missing" and "G12" in res["missing"]


def test_hurwitz_zeta_available():
    assert float(mpmath.zeta(2, 1)) == pytest.approx(math.pi ** 2 / 6)
