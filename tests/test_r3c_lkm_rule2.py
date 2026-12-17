"""R3c (blind checker), run 21: rule LK-M2 (helium/checks/r3c/lkm_rule2.py, NOTES.md 8ac) on made-up points only.
No helium point is read: every number below is invented to exercise the guards and the arithmetic of the rule.
"""
import os
import sys

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import lkm_rule2  # noqa: E402

M = mp.mpf
DDL = M("0.0545")


def pt(v, spread=M("1e-6"), gap=M("1e-6"), noise=1e-60, dDdl=DDL):
    return {"M2": v - 2 * spread, "M3": v + spread, "M4": v, "gap": gap, "noise": noise, "dDdl": dDdl}


def made_up(s7=M("-5e-6")):
    F4, F5, F6, X4 = M("0.0050"), M("0.00490"), M("0.00480"), M("0.0049")
    P = {
        "F3": pt(M("0.0060")), "F3_2e-4": pt(M("0.0060") - M("1e-9")), "F4": pt(F4), "F5": pt(F5), "F6": pt(F6),
        "X3": pt(M("0.0058")), "X4": pt(X4, M("5e-6")), "A3": pt(M("0.0060")), "A4": pt(F4 + M("1e-10")),
        "X5": pt(M("0.00480"), gap=M("1e-6")), "X6": pt(M("0.00479"), gap=M("1e-7")),
        "W4": pt(X4 - M("2e-5")), "H4": pt(F4 - M("1e-6")), "H5": pt(F5 - M("2e-5"), gap=M("1e-6")),
        "P10": pt(F5 + M("3e-7")), "K5": pt(F5 + M("5e-6")), "F4K": pt(F4 + M("8e-6")), "F6K": pt(F6 + M("2e-6")),
        # new: s7 = X7 - X6; d6 = H6 - F6 = -4e-6
        "X7": pt(M("0.00479") + s7, gap=M("1e-8")), "H6": pt(F6 - M("4e-6"), gap=M("1e-7")),
    }
    return P


def expected_u(U_om):
    U_lad, U_xlad, U_pr = 2 * M("4e-6"), 2 * M("1e-5"), 2 * M("2e-5")      # |X6 - F6| = 1e-5 > |d6|
    U_psi, u_K, U_lam = 2 * M("3e-7"), 2 * M("2e-6"), M("1e-9") + M("1e-10")
    return U_om + U_lad + U_xlad + U_pr + U_psi + u_K + U_lam + M(1e-60)


def test_value_and_u_on_made_up_points():
    out = lkm_rule2.apply(made_up())
    assert out["outcome"] == "value", out
    s6, s7 = M("-1e-5"), M("-5e-6")
    r = s7 / s6
    T = s7 * r / (1 - r)                                  # geometric tail, -5e-6
    assert abs(M(out["V"]) - (M("0.00479") + s7 + T)) < M("1e-12")
    assert abs(M(out["u"]) - expected_u(2 * abs(s6) + abs(T))) < M("1e-12")


def test_sign_change_gives_no_tail_and_doubled_larger_step():
    out = lkm_rule2.apply(made_up(s7=M("4e-6")))      # r7 = -0.4
    assert out["outcome"] == "value", out
    assert M(out["omega"]["T"]) == 0
    assert abs(M(out["V"]) - (M("0.00479") + M("4e-6"))) < M("1e-12")
    assert abs(M(out["u"]) - expected_u(2 * M("1e-5"))) < M("1e-12")


def test_each_guard_can_fail():
    for s7 in (M("2e-5"), M("-9e-6")):                 # |s7| > |s6|; r7 = 0.9, a tail too slow
        out = lkm_rule2.apply(made_up(s7))
        assert out["outcome"] != "value" and not out["guards"]["G1"], (s7, out["guards"])
    cases = {
        "G2": lambda P: P.update(X7=pt(P["X7"]["M4"], M("9e-6"), M("1e-8"))),        # tail-model spread above X4's
        "G3": lambda P: P.update(H6=pt(P["F6"]["M4"] - M("3e-5"), gap=M("1e-7"))),     # density step grows
        "G4": lambda P: P["X7"].update(gap=M("2e-7")),                                 # T1dx gap does not fall
        "G5": lambda P: P["H6"].update(noise=1e-11),
        "G6": lambda P: P["H6"].update(dDdl=DDL * (1 + M("1e-9"))),                    # a store with another psi
    }
    for guard, change in cases.items():
        P = made_up()
        change(P)
        out = lkm_rule2.apply(P)
        assert out["outcome"] != "value" and not out["guards"][guard], (guard, out["guards"])
        assert all(v for k, v in out["guards"].items() if k != guard), (guard, out["guards"])


def test_missing_point_gives_no_value():
    P = made_up()
    del P["X7"]
    out = lkm_rule2.apply(P)
    assert out["outcome"].startswith("no value") and "X7" in out["missing"]
