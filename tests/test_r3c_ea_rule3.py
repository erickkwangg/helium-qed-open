"""R3c (blind checker), run 5: tests of helium/checks/r3c/ea_rule3.py (rule EA-3, NOTES.md 4k) on made-up points.

Made-up numbers only: no computed, published or lead value of E'_A appears here.
"""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ea_rule3  # noqa: E402

E4 = ea_rule3.E4


def made_up():
    """A series that passes every guard: depth steps -4e-3 and -1e-3 (ratio 1/4), degree -2e-5, psi steps
    -4e-5 and -2e-5 (ratio 1/2), quadrature 1e-9, additivity 1e-8."""
    base = -10.0
    v = {"D2_l3": base, "D3_l3": base - 4e-3, "D3_l4": base - 4e-3 + 1e-12}
    v["A"] = v["D3_l4"] - 1e-3
    v["B"] = v["A"] + 1e-9
    v["C"] = v["A"] - 2e-5
    v["E12"] = v["A"] - 4e-5
    v["E14"] = v["E12"] - 2e-5
    v["S10_0"] = base + 1.0
    v["S12_0"] = v["S10_0"] - 4e-5 - 1e-8      # so X = (E12 - S12_0) - (A - S10_0) = 1e-8
    return {k: (x, 1e-10, E4) for k, x in v.items()}


def test_value_and_u_follow_the_rule():
    res = ea_rule3.apply(made_up())
    assert res["outcome"] == "value"
    assert res["r_d"] == pytest.approx(0.25, rel=1e-6)
    assert res["r_psi"] == pytest.approx(0.5, rel=1e-6)
    T_d = -1e-3 * 0.25 / 0.75
    T_psi = -2e-5 * 0.5 / 0.5
    pts = made_up()
    V = pts["E14"][0] - 2e-5 + T_d + T_psi
    assert res["V"] == pytest.approx(V, abs=1e-12)
    u = (2 * 2e-5 + abs(T_psi)) + (2 * 1e-3 + abs(T_d)) + 2 * 2e-5 + 1e-9 + 1e-8 + 1e-10
    assert res["u"] == pytest.approx(u, rel=1e-6)
    assert res["X"] == pytest.approx(1e-8, abs=1e-12)
    assert res["check E16"] == "not computed yet"


def test_no_value_when_a_point_is_missing_or_a_guard_fails():
    pts = made_up()
    del pts["B"]
    assert ea_rule3.apply(pts)["outcome"].startswith("no value: a point is missing")
    pts = made_up()
    pts["C"] = (pts["A"][0] + 1e-6, 1e-10, E4)                 # degree step rises: G3
    assert "G3 monotone" in ea_rule3.apply(pts)["outcome"]
    pts = made_up()
    pts["E14"] = (pts["E12"][0] + 1e-5, 1e-10, E4)             # psi steps change sign: G5
    assert "G5 psi ratio" in ea_rule3.apply(pts)["outcome"]
    pts = made_up()
    pts["A"] = (pts["A"][0], 2e-6, E4)                         # noise shift too large: G1
    assert "G1 rounding" in ea_rule3.apply(pts)["outcome"]
    pts = made_up()
    pts["E12"] = (pts["E12"][0], 1e-10, E4 + 2e-5)             # first order off: G2
    assert "G2 first order" in ea_rule3.apply(pts)["outcome"]


def test_check_point_can_only_withdraw():
    pts = made_up()
    s2, r = -2e-5, 0.5
    pts["E16"] = (pts["E14"][0] + s2 * r + 1e-6, 1e-10, E4)      # close to the prediction
    res = ea_rule3.apply(pts)
    assert res["outcome"] == "value" and res["check E16"]["passes (|difference| <= u)"]
    assert res["V"] == pytest.approx(ea_rule3.apply(made_up())["V"], abs=0)
    pts["E16"] = (pts["E14"][0] - 1.0, 1e-10, E4)                # far off
    assert ea_rule3.apply(pts)["outcome"] == "value withdrawn: the check E16 fails"
