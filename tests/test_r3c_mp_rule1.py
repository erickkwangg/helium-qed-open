"""R3c (blind checker), run 17: rule MP-1 (helium/checks/r3c/mp_rule1.py, NOTES.md 8a) on made-up points, and the m/M series."""
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import mp_rule1  # noqa: E402


def test_series_coefficients():
    coefs, (x, e0, e1, e2) = mp_rule1.series()
    assert sp.simplify(coefs[0] - e0) == 0
    assert sp.simplify(coefs[1] - (e1 - e0)) == 0
    assert sp.simplify(coefs[2] - (e0 - 2 * e1 + e2)) == 0


def _pt(om, e1, e2, d1=None, E0="-2.1752293", E0c=None):
    return {"omega": om, "e1": e1, "e2": e2, "d1": d1 if d1 is not None else e1, "E0": E0,
            "E0_cache": E0c if E0c is not None else E0}


def good():
    e1 = {8: "0.0100", 10: "0.0101", 12: "0.01012", 14: "0.010124", 16: "0.0101248"}
    e2 = {8: "-0.200", 10: "-0.201", 12: "-0.2012", 14: "-0.20124", 16: "-0.201248"}
    P = {om: _pt(om, e1[om], e2[om]) for om in mp_rule1.OMEGAS}
    P["12_lam7"] = _pt(12, e1[12], "-0.2012000000001")
    return P


def test_value_and_u():
    out = mp_rule1.apply(good())
    assert out["outcome"] == "value", out
    assert abs(float(out["eps1"]) - 0.0101248) < 1e-15 and abs(float(out["u_eps1"]) - 1.6e-6) < 1e-15
    assert abs(float(out["eps2"]) + 0.201248) < 1e-15 and abs(float(out["u_eps2"]) - 1.6e-5) < 1e-15
    c = [float(v) for v in out["series_m_over_M"]["c"]]
    assert abs(c[1] - (0.0101248 + 2.1752293)) < 1e-12
    assert abs(c[2] - (-2.1752293 - 2 * 0.0101248 - 0.201248)) < 1e-12


def test_each_guard_can_fail():
    P = good(); P[16]["e1"] = "0.0101290"                    # last step 5e-6, not smaller than 4e-6
    assert mp_rule1.apply(P)["guards"]["G1"] is False
    P = good(); P[14]["d1"] = "0.010124000001"                # two paths differ by 1e-12 + ...
    assert mp_rule1.apply(P)["guards"]["G2"] is False
    P = good(); P[8]["e2"] = "0.001"                          # a positive second order
    assert mp_rule1.apply(P)["guards"]["G3"] is False
    P = good(); P["12_lam7"]["e2"] = "-0.20120001"            # lambda check off by 1e-8
    assert mp_rule1.apply(P)["guards"]["G4"] is False
    P = good(); P[10]["E0_cache"] = "-2.17522931"             # eigenvalue not reproduced
    out = mp_rule1.apply(P)
    assert out["guards"]["G5"] is False and out["eps1"] is None
