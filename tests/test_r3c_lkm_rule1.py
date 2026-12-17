"""R3c (blind checker), run 20: rule LK-M1 (helium/checks/r3c/lkm_rule1.py, NOTES.md 8x) on made-up points only.
No helium point is read: every number below is invented to exercise the guards and the arithmetic of the rule.
"""
import os
import sys

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import lkm_rule1  # noqa: E402

M = mp.mpf


def pt(v, spread=M("1e-6"), gap=M("1e-6"), noise=1e-60):
    return {"M2": v - 2 * spread, "M3": v + spread, "M4": v, "gap": gap, "noise": noise}


def made_up():
    P = {
        "F3": pt(M("0.0060")), "F3_2e-4": pt(M("0.0060") - M("1e-9")), "F4": pt(M("0.0050"), M("5e-6"), M("1e-5")),
        "F5": pt(M("0.0049")), "F6": pt(M("0.0048")),
        "X3": pt(M("0.0058")), "X4": pt(M("0.0049"), M("5e-6"), M("1e-5")), "A3": pt(M("0.0060")),
        # new: steps on T1dx -9e-4, -4e-5, -1e-5 (ratios 0.044, 0.25)
        "X5": pt(M("0.00486"), M("2e-6"), M("1e-6")), "X6": pt(M("0.00485"), M("1e-6"), M("1e-7")),
        "W4": pt(M("0.0049") - M("2e-5")), "H4": pt(M("0.0050") - M("4e-5")), "H5": pt(M("0.0049") - M("1e-5")),
        "P10": pt(M("0.0049") + M("3e-7")), "K5": pt(M("0.0049") + M("2e-6")), "A4": pt(M("0.0050") + M("1e-10"), M("5e-6"), M("1e-5")),
    }
    return P


def test_value_and_u_on_made_up_points():
    P = made_up()
    out = lkm_rule1.apply(P)
    assert out["outcome"] == "value", out
    s5, s6 = M("-4e-5"), M("-1e-5")
    T, _, ok = lkm_rule1.tail({4: -9e-4, 5: float(s5), 6: float(s6)}, 6, "degree")
    assert ok
    V = M("0.00485") + T
    u = (2 * abs(s6) + abs(M(T)) + 2 * M("2e-5") + 2 * M("1e-5") + 2 * M("3e-7") + max(M("1e-6"), M("2e-6"))
         + M("1e-9") + M(1e-60))
    assert abs(M(out["V"]) - V) < M("1e-12")          # printed to 10 digits
    assert abs(M(out["u"]) - u) < M("1e-12")
    assert M(T) < 0                                  # the tail follows the sign of the steps


def test_each_guard_can_fail():
    cases = {
        "G1": ("X6", M("0.00487")),                  # s6 > 0
        "G2": ("X6", None),                          # tail-model spread at X6 above X4's
        "G3": ("H5", M("0.0049") - M("5e-5")),       # density step grows
        "G4": ("W4", M("0.0049") - M("8e-5")),       # looser pruning moves lkM by more than half of x4 (|x4| = 1e-4)
        "G5": ("A4", M("0.0050") + M("2e-8")),       # derivative path misses the central difference
    }
    for guard, (name, val) in cases.items():
        P = made_up()
        if guard == "G2":
            P["X6"] = pt(M("0.00485"), M("9e-6"), M("1e-7"))
        else:
            P[name] = pt(val, *([M("1e-6"), M("1e-7")] if name == "X6" else [M("5e-6"), M("1e-5")] if name == "A4"
                                else []))
        out = lkm_rule1.apply(P)
        assert out["outcome"] != "value" and not out["guards"][guard], (guard, out["guards"])
    P = made_up()
    P["X5"]["noise"] = 1e-11
    assert not lkm_rule1.apply(P)["guards"]["G6"]
    P = made_up()
    P["X6"]["gap"] = M("2e-6")                        # the T1dx gap does not fall from omega 5 to 6
    assert not lkm_rule1.apply(P)["guards"]["G7"]


def test_missing_point_gives_no_value():
    P = made_up()
    del P["X6"]
    out = lkm_rule1.apply(P)
    assert out["outcome"].startswith("no value") and "X6" in out["missing"]
