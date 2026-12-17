"""R3c (blind checker), run 16: rule LK-1 for ln k0 (helium/checks/r3c/lk_rule1.py, NOTES.md 6l) on made-up points:
a set that passes every guard, with V and u checked by hand, and one change per guard that makes it fail."""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import lk_rule1  # noqa: E402


def _pt(m4, m3=None, m2=None, gap=1e-8, noise=1e-20):
    m4 = mp.mpf(m4)
    return {"M4": m4, "M3": mp.mpf(m3) if m3 is not None else m4 + mp.mpf("1e-6"),
            "M2": mp.mpf(m2) if m2 is not None else m4, "p2": mp.mpf(5), "p2N": mp.mpf(5) - mp.mpf(gap),
            "noise": noise}


def good():
    # omega steps 1e-4, 2.5e-5, 6e-6, 1.5e-6 (ratios 0.25, 0.24, 0.25)
    P = {
        "F4": _pt("4.0", gap=1e-5), "F5": _pt("4.0001", gap=1e-6), "F6": _pt("4.000125", m3="4.000127", gap=1e-7),
        "F6_3000": _pt("4.000131"), "P10": _pt("4.00010003", m3="4.00010098"), "R4": _pt("3.999"),
        "F7": _pt("4.000131", m3="4.000132", gap=1e-8), "F7_3000": _pt("4.000135"),
        "C8": _pt("4.0001325", gap=1e-9), "H4": _pt("4.0000002"), "P12": _pt("4.00010002"),
        "Q4": _pt("4.000000001"), "A4": _pt("4.0"),
    }
    return P


def test_all_guards_pass_and_value():
    out = lk_rule1.apply(good())
    assert out["outcome"] == "value", out
    s7 = mp.mpf("6e-6")
    r = s7 / mp.mpf("2.5e-5")
    T_geo = s7 * r / (1 - r)
    T = mp.mpf(out["omega"]["T"])
    assert T >= T_geo * (1 - mp.mpf("1e-6"))               # the larger of the geometric and power-law tails
    V = mp.mpf("4.000131") + T
    assert abs(mp.mpf(out["V"]) - V) < mp.mpf("1e-9")
    u = (2 * s7 + T) + max(mp.mpf("1e-6"), mp.mpf("4e-6")) + 2 * mp.mpf("2e-7") + mp.mpf("1e-7") + 2 * mp.mpf("1e-9")
    assert abs(mp.mpf(out["u"]) - u) < mp.mpf("1e-12") + mp.mpf("1e-9")


def _fails(P, guard):
    out = lk_rule1.apply(P)
    assert out["guards"][guard] is False, out["guards"]
    assert out["V"] is None and out["outcome"].startswith("no value")


def test_each_guard_can_fail():
    P = good(); P["F7"] = _pt("4.000124")                       # s7 < 0
    _fails(P, "G1")
    P = good(); P["F7"] = _pt("4.000150", m3="4.000151")          # s7/s6 = 1 > 6/7
    _fails(P, "G1")
    P = good(); P["F7"] = _pt("4.000131", m3="4.000141")          # M3 - M4 at 7 above that at 6
    _fails(P, "G2")
    P = good(); P["F7_3000"] = _pt("4.000141")                    # K0 difference at 7 above that at 6
    _fails(P, "G2")
    P = good(); P["H4"] = _pt("4.0002")                           # ladder change > 0.1 of the ratio-4 change
    _fails(P, "G3")
    P = good(); P["P12"] = _pt("4.0001005")                       # psi check above U_psi
    _fails(P, "G4")
    P = good(); P["Q4"] = _pt("4.00000002")                       # quadrature change > 1e-8
    _fails(P, "G5")
    P = good(); P["A4"] = _pt("4.000000000001", m3="4.0000010000")   # reproduction off by 1e-12 in M4 (> tol after M3)
    P["A4"]["M2"] = P["F4"]["M2"] + mp.mpf("2e-12")
    _fails(P, "G6")
    P = good(); P["C8"]["noise"] = 1e-11                          # rounding bound too large
    _fails(P, "G7")
    P = good(); P["F7"]["p2N"] = P["F7"]["p2"] + 1                 # <p^2>_N above <p^2>
    _fails(P, "G8")
    P = good(); P["C8"] = _pt("4.0001400", gap=1e-9)               # s8 > s7
    _fails(P, "G9")
    P = good(); P["C8"] = _pt("4.000130", gap=1e-9)                # s8 < 0
    _fails(P, "G9")


def test_missing_point():
    P = good(); del P["C8"]
    out = lk_rule1.apply(P)
    assert out["missing"] == ["C8"] and out["outcome"].startswith("no value")


def test_tail_model_spread_shrinks_is_measured_on_both_sides():
    P = good()
    out = lk_rule1.apply(P)
    want = max(abs(P["F7"]["M3"] - P["F7"]["M4"]), abs(P["F7_3000"]["M4"] - P["F7"]["M4"]))
    assert abs(mp.mpf(out["tail_model"]["u_K"]) - want) < mp.mpf("1e-15")
    assert want == abs(P["F7_3000"]["M4"] - P["F7"]["M4"])       # here the K0 difference is the larger
