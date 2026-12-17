"""R3c (blind checker), run 24: tests of rules XBC-2 and DX-2 (helium/checks/r3c/xbc_rule2.py, NOTES.md 8aw) on made-up points.

(1) A made-up series whose probe noise exceeds XBC-1's 1e-8 but is a small share of u passes XBC-2 with XBC-1's V and u.
(2) G1' (noise > 0.1 u), G7 (seed-11 noise > 0.1 u) and G8 (|C11' - C11| > 0.1 u) each fail when they should.
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import xbc_rule1 as xr  # noqa: E402
import xbc_rule2 as x2  # noqa: E402


def made_up(noise=3e-8, q=0.7):
    P = {}
    for n in xr.NS:
        P[f"F14_n{n}"] = (-0.05 + 1e-3 * q ** n, noise)
    F10 = P["F14_n10"][0]
    for k in range(4):
        P[f"F14_n10_D{k}"] = (F10 + 1e-6 * 0.25 ** k, noise)
    P["F12_n10"] = (F10 + 2e-8, noise)
    P["F10_n10"] = (F10 + 8e-8, noise)
    P["Fq14_n10"] = (F10 + 2e-11, 0.0)
    P["C11"] = (F10 + 1e-6, 2e-7)
    P["C16"] = (F10 - 2e-8, noise)
    return P


def chk(n7=4e-8, d8=1e-9):
    return {"G7": {"noise seed 11": n7}, "G8": {"C11' - C11": d8, "C11 (ladder4)": 0.0}, "consistent": {"a": True}}


def test_passes_with_xbc1_value_and_u():
    P = made_up()
    r1 = xr.apply_term(P, {"a": True})
    assert r1["value"] is None and not r1["guards"]["G1 noise"]          # XBC-1 rejects it on noise alone
    r2 = x2.apply_term2(P, {"a": True}, chk(), P["C11"][0])
    assert all(r2["guards"].values())
    assert r2["value"] == r1["rejected V, u"][0] and r2["u"] == r1["rejected V, u"][1]


def test_new_guards_fail():
    P = made_up()
    u = xr.apply_term(P, {"a": True})["rejected V, u"][1]
    assert not x2.apply_term2(made_up(noise=0.2 * u), {"a": True}, chk(), 0.0)["guards"]["G1' noise <= 0.1 u"]
    assert not x2.apply_term2(P, {"a": True}, chk(n7=0.2 * u), 0.0)["guards"]["G7 seed-11 noise <= 0.1 u"]
    assert not x2.apply_term2(P, {"a": True}, chk(d8=-0.2 * u), 0.0)["guards"]["G8 |C11' - C11| <= 0.1 u"]
    assert x2.apply_term2(P, {"a": True}, chk(d8=-0.2 * u), 0.0)["value"] is None
