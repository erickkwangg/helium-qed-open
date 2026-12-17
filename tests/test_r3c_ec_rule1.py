"""R3c (blind checker), run 7: tests of helium/checks/r3c/ec_rule1.py (rule EC-1 for E_C, NOTES.md 5h).

1. The subset solver equals run_ebc.second_order on the full basis and on a nested subset (small psi, small rule).
2. The rule on made-up points (no real point is used): the choice of n*, the guards, the tails, V and u.
"""
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import ec_rule1 as r  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402


def test_subset_solver_matches_run_ebc(tmp_path):
    path = small_state(tmp_path)
    state = ops.load_state(path)
    with open(path) as fh:
        E_str = json.load(fh)["energy"]
    sign = run_ebc.SIGN["C"]
    q = ops.rule(nR=4, nq=4, nr=6, graded0=12)
    big = run_ebc.ladder_basis(2, sign, (640,))
    small = run_ebc.ladder_basis(1, sign)
    b = run_ebc.b_vector(state, big, sign, q, "C")
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in big]
    pl = r.Plain(prims, sign, E_str)
    full = pl.solve(list(range(len(big))), [b])[0]
    ref = run_ebc.WEIGHT["C"] * run_ebc.second_order(big, sign, state["E"], [b])[0]
    assert full == pytest.approx(ref, rel=1e-12)
    key = [(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in big]
    idx = sorted(key.index((f.a, f.b, f.c, str(f.alpha), str(f.beta))) for f in small)
    sub = pl.solve(idx, [b])[0]
    b_small = run_ebc.b_vector(state, small, sign, q, "C")
    ref_small = run_ebc.WEIGHT["C"] * run_ebc.second_order(small, sign, state["E"], [b_small])[0]
    assert sub == pytest.approx(ref_small, rel=1e-9)
    assert full < sub < 0


def made_up(noise10=1e-12, ratio=0.6, depth_ratio=0.25, psi=(-4e-9, -1.2e-9)):
    P = {}
    F = {6: -1.1e-3}
    for n in range(7, 11):
        F[n] = F[n - 1] - 3e-7 * ratio ** (n - 8)
    for n in range(6, 11):
        P[f"F14_n{n}"] = (F[n], 1e-12)
    P["F14_n10"] = (F[10], noise10)
    ds = {k: -1e-7 * depth_ratio ** (k - 1) for k in range(1, 5)}
    for n in (8, 9, 10):
        vals = {4: F[n]}
        for k in (3, 2, 1, 0):
            vals[k] = vals[k + 1] - ds[k + 1]
        for k in range(4):
            P[f"F14_n{n}_D{k}"] = (vals[k], 1e-12)
        P[f"F12_n{n}"] = (F[n] - psi[1], 1e-12)
        P[f"F10_n{n}"] = (F[n] - psi[1] - psi[0], 1e-12)
    P["Q10_n8_D1"] = (-1.0e-3, 1e-12)
    P["L3_n8_D1"] = (-1.0e-3 + 1e-11, 0.0)
    return P, F, ds


def test_value_at_n10():
    P, F, ds = made_up()
    res = r.apply(P)
    assert res["outcome"] == "value", res
    assert res["n*"] == 10
    t = F[10] - F[9]
    rr = t / (F[9] - F[8])
    assert rr == pytest.approx(0.6)
    T_geo = t * rr / (1 - rr)
    T_pow, _ = r.power_tail(t, rr, 10)
    T_deg = T_pow if abs(T_pow) >= abs(T_geo) else T_geo
    T_d = ds[4] * 0.25 / 0.75
    s1, s2 = -4e-9, -1.2e-9
    T_psi = s2 * (s2 / s1) / (1 - s2 / s1)
    assert res["V"] == pytest.approx(F[10] + T_deg + T_d + T_psi, abs=1e-15)
    u = 2 * abs(t) + abs(T_deg) + 2 * abs(ds[4]) + abs(T_d) + 2 * abs(s2) + abs(T_psi) + 1e-11 + 1e-12
    assert res["u"] == pytest.approx(u, rel=1e-6)


def test_noisy_n10_ends_the_series_at_9():
    P, F, _ = made_up(noise10=1e-6)
    res = r.apply(P)
    assert res["n*"] == 9
    assert res["outcome"] == "value", res
    assert res["base F(14; n*; D4)"] == F[9]


def test_tiny_psi_steps_count_as_converged():
    P, _, _ = made_up(psi=(3e-12, -2e-12))
    res = r.apply(P)
    assert res["outcome"] == "value", res
    assert res["T_psi"] == 0.0


def test_psi_steps_of_opposite_sign_give_no_value():
    P, _, _ = made_up(psi=(-4e-9, +3e-9))
    res = r.apply(P)
    assert not res["guards"]["G8 psi"]


def test_slow_degree_ratio_gives_no_value():
    P, _, _ = made_up(ratio=0.95)
    res = r.apply(P)
    assert not res["guards"]["G5 degree"]


def test_rising_depth_step_gives_no_value():
    P, _, _ = made_up()
    v, n = P["F14_n10_D3"]
    P["F14_n10_D3"] = (P["F14_n10"][0] - 1e-11, n)
    res = r.apply(P)
    assert not res["guards"]["G3 monotone"]
