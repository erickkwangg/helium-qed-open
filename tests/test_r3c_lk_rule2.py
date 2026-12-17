"""R3c (blind checker), run 17: rule LK-2 for ln k0 (helium/checks/r3c/lk_rule2.py, NOTES.md 6r) on made-up points:
a set that passes every guard, with V and u checked by hand, and one change per guard that makes it fail."""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import lk_rule2  # noqa: E402
from ec_rule1 import tail  # noqa: E402


def _pt(m4, m3=None, m2=None, gap=1e-8, noise=1e-20):
    m4 = mp.mpf(m4)
    return {"M4": m4, "M3": mp.mpf(m3) if m3 is not None else m4 + mp.mpf("1e-6"),
            "M2": mp.mpf(m2) if m2 is not None else m4, "p2": mp.mpf(5), "p2N": mp.mpf(5) - mp.mpf(gap),
            "noise": noise}


def good():
    # T1d omega steps 1e-4, 2.5e-5, 3e-6, 6e-7 (ratios 0.25, 0.12, 0.2); density steps 1.4e-4, 2.4e-5, 4e-6 (rho6 = 1/6)
    return {
        "F4": _pt("4.0", gap=1e-5), "F5": _pt("4.0001", gap=1e-6),
        "F6": _pt("4.000125", m3="4.0001275", gap=1e-7), "F6_3000": _pt("4.000132"),
        "F7": _pt("4.000128", gap=1e-8), "F7_3000": _pt("4.000134"),
        "C8": _pt("4.0001286", m3="4.0001306", gap=1e-9),
        "H4": _pt("4.00014", gap=5e-6), "H5": _pt("4.000124", gap=5e-7), "H6": _pt("4.000129", gap=5e-8),
        "P10": _pt("4.00010003", m3="4.00010099"), "P12": _pt("4.00010002"),
        "Q4": _pt("4.000000001"), "R3": _pt("3.99"), "A3": _pt("3.99"),
    }


def test_all_guards_pass_and_value():
    out = lk_rule2.apply(good())
    assert out["outcome"] == "value", out
    T, info, ok = tail({6: 2.5e-5, 7: 3e-6, 8: 6e-7}, 8, "degree")
    assert ok and T >= 6e-7 * 0.2 / 0.8 * (1 - 1e-9)          # the larger of the geometric and power-law tails
    assert abs(mp.mpf(out["omega"]["T"]) - mp.mpf(T)) < mp.mpf("1e-15")
    V = mp.mpf("4.0001286") + mp.mpf(T)
    assert abs(mp.mpf(out["V"]) - V) < mp.mpf("1e-9")
    U_lad = 2 * mp.mpf("4e-6") * (mp.mpf("4e-6") / mp.mpf("2.4e-5"))
    assert abs(mp.mpf(out["ladder"]["U"]) - U_lad) < mp.mpf("1e-14")
    u = (2 * mp.mpf("6e-7") + mp.mpf(T)) + mp.mpf("6e-6") + U_lad + mp.mpf("1e-7") + 2 * mp.mpf("1e-9")
    assert abs(mp.mpf(out["u"]) - u) < mp.mpf("1e-12")


def _fails(P, guard):
    out = lk_rule2.apply(P)
    assert out["guards"][guard] is False, out["guards"]
    assert out["V"] is None and out["outcome"].startswith("no value")
    others = {k: v for k, v in out["guards"].items() if k != guard}
    return others


def test_each_guard_can_fail():
    P = good(); P["C8"] = _pt("4.0001279", m3="4.0001299", gap=1e-9)      # s8 < 0
    _fails(P, "G1")
    P = good(); P["C8"] = _pt("4.0001307", m3="4.0001327", gap=1e-9)      # s8/s7 = 0.9 > 7/8
    _fails(P, "G1")
    P = good(); P["C8"]["M3"] = P["C8"]["M4"] + mp.mpf("3e-6")             # M3 - M4 at 8 above that at 6
    _fails(P, "G2")
    P = good(); P["F7_3000"] = _pt("4.000136")                             # K0 difference at 7 above that at 6
    _fails(P, "G2")
    P = good(); P["H6"] = _pt("4.000124", gap=5e-8)                        # density step at 6 negative
    _fails(P, "G3")
    P = good(); P["H6"] = _pt("4.000138", gap=5e-8)                        # rho6 = 13/24 > 1/2
    _fails(P, "G3")
    P = good(); P["P12"] = _pt("4.0001005")                                # psi check above U_psi
    _fails(P, "G4")
    P = good(); P["Q4"] = _pt("4.00000002")                                # quadrature change > 1e-8
    _fails(P, "G5")
    P = good(); P["A3"]["M2"] = P["R3"]["M2"] + mp.mpf("2e-12")            # reproduction off by 2e-12
    _fails(P, "G6")
    P = good(); P["H6"]["noise"] = 1e-11                                   # rounding bound too large
    _fails(P, "G7")
    P = good(); P["H6"]["p2N"] = P["H6"]["p2"] - mp.mpf("2e-7")            # T1h's gap at 6 above T1d's
    _fails(P, "G8")
    P = good(); P["H6"]["p2N"] = P["H6"]["p2"] + 1                         # <p^2>_N above <p^2>
    _fails(P, "G8")
    P = good(); P["H5"] = _pt("4.0003", gap=5e-7); P["H6"] = _pt("4.000145", gap=5e-8)   # rho6 = 0.1, but H6 - V > u
    others = _fails(P, "G9")
    assert all(others.values()), others


def test_missing_point():
    P = good(); del P["H6"]
    out = lk_rule2.apply(P)
    assert out["missing"] == ["H6"] and out["outcome"].startswith("no value")


def test_u_K_takes_the_larger_tail_model_measure():
    P = good()
    out = lk_rule2.apply(P)
    want = max(abs(P["C8"]["M3"] - P["C8"]["M4"]), abs(P["F7_3000"]["M4"] - P["F7"]["M4"]))
    assert abs(mp.mpf(out["tail_model"]["u_K"]) - want) < mp.mpf("1e-15")
