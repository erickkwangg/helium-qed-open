"""R3c (blind checker), run 6: tests of helium/checks/r3c/ea_rule4.py (rule EA-4, NOTES.md 4m) on made-up points.

The points imitate the shape of the real ones (no real point is used): the choice of tau*, the guards G0, G1'
and G8, and the formula for V and u.
"""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ea_rule4 as r4  # noqa: E402

E4 = -2.16447799
A = -17.18


def made_up():
    E12 = A - 3e-5
    pts = {"A": (A, 4e-11, E4), "B": (A + 1e-12, 4e-11, E4), "C": (A - 1e-5, 4e-11, E4), "E12": (E12, 4e-8, E4),
           "E14": (A - 1.0, 1e-3, E4), "D3_l4": (A + 5e-5, 4e-11, E4), "D3_l3": (A + 5e-5, 4e-11, E4),
           "D2_l3": (A + 2.5e-4, 1e-10, E4), "S10_0": (A + 4e-3, 4e-11, E4), "S12_0": (E12 + 4e-3 + 9e-6, 2e-8, E4)}
    cut = {1e-8: 3e-6, 1e-9: 1e-6, 1e-10: 3e-7, 1e-11: 1e-7, 1e-12: 3e-8, 1e-13: 1e-8, 1e-14: 3e-9}
    c12 = {0.0: (E12, 4e-8)}
    c12.update({t: (E12 + c, 1e-10) for t, c in cut.items()})
    noise14 = {1e-8: 1e-12, 1e-9: 1e-11, 1e-10: 1e-9, 1e-11: 5e-7, 1e-12: 2e-6, 1e-13: 1e-4, 1e-14: 1e-3}
    c14 = {0.0: (A - 1.0, 1e-3)}
    c14.update({t: (E12 - 2e-5 + 2 * c, noise14[t]) for t, c in cut.items()})
    return pts, c12, c14


def test_value():
    pts, c12, c14 = made_up()
    res = r4.apply(pts, c12, c14)
    assert res["outcome"] == "value", res
    assert res["tau*"] == 1e-11
    E12 = A - 3e-5
    e14 = E12 - 2e-5 + 2e-7
    s1, s2 = E12 - A, e14 - E12
    r = s2 / s1
    d4, d3 = -5e-5, -2e-4
    rd = d4 / d3
    V = e14 + (-1e-5) + d4 * rd / (1 - rd) + s2 * r / (1 - r)
    assert res["V"] == pytest.approx(V, abs=1e-12)
    t14 = 2 * abs(2e-7 - 6e-7)
    assert res["t14"] == pytest.approx(t14, abs=1e-13)
    e_lo = e14 - t14
    s_lo = e_lo - E12
    V_lo = e_lo + (-1e-5) + d4 * rd / (1 - rd) + s_lo * (s_lo / s1) / (1 - s_lo / s1)
    trunc = abs(V_lo - V)
    u = (2 * abs(s2) + abs(s2 * r / (1 - r)) + 2 * abs(d4) + abs(d4 * rd / (1 - rd)) + 2e-5 + 1e-12 + 9e-6
         + 5e-7 + trunc)
    assert res["u"] == pytest.approx(u, rel=1e-9)


def test_no_tau_passes_rounding():
    pts, c12, c14 = made_up()
    c14 = {t: (v, 1e-3) for t, (v, _) in c14.items()}
    res = r4.apply(pts, c12, c14)
    assert res["outcome"].startswith("no value") and "G1'" in res["outcome"]


def test_only_the_largest_tau_passes():
    pts, c12, c14 = made_up()
    c14 = {t: (v, 1e-12 if t == 1e-8 else 1e-3) for t, (v, _) in c14.items()}
    res = r4.apply(pts, c12, c14)
    assert res["outcome"].startswith("no value") and "G1'" in res["outcome"]


def test_truncation_guard():
    pts, c12, c14 = made_up()
    E12 = A - 3e-5
    c12[1e-10] = (E12 + 5e-6, 1e-10)      # dropping costs 5e-6 at E12, while the last tau step is zero
    c12[1e-11] = (E12 + 5e-6, 1e-10)
    res = r4.apply(pts, c12, c14)
    assert res["outcome"].startswith("no value") and "G8" in res["outcome"]


def test_same_b_guard():
    pts, c12, c14 = made_up()
    c12[0.0] = (c12[0.0][0] + 1e-8, 4e-8)
    res = r4.apply(pts, c12, c14)
    assert res["outcome"].startswith("no value") and "G0" in res["outcome"]
