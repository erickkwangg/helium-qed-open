"""R3c (blind checker), run 33: rule EI-3's arithmetic (ei_rule3.apply, NOTES.md 8ca) on made-up points (those of
tests/test_r3c_ei_rule1.py): its value is EI-1's formula, its input error adds the swap's change of that value and kappa times
the second store's b1 change (plus the psi-direction allowance), and its guards stop it. No helium number."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import ei_rule1  # noqa: E402
import ei_rule2  # noqa: E402
import ei_rule3  # noqa: E402
from test_r3c_ei_rule1 import A, B, E41, made_up  # noqa: E402

CHECKS2 = {"union": [6e-16, 2e-18], "S12": [8e-12, 1.3e-11]}      # EI-2's S(12) numbers are not used by EI-3


def data(swap=None, chunk=None, d_chunk=3e-16):
    P, limit = made_up(F13=(A + B / 169, 1e-5))
    rows2 = {k: {"d": [P[k][0]] * 4} for k in list(ei_rule2.RESOLVE) + ["S12_R10"]}
    rows3 = {k: {"d": [P[k][0]] * 4} for k in ei_rule2.RESOLVE}
    for k, x in (swap or {}).items():
        rows2[k]["d"][1] = P[k][0] + x
    for k, xs in (chunk or {}).items():
        rows3[k]["d"] = [P[k][0]] + [P[k][0] + x for x in xs]
    checks3 = {"b": [d_chunk, 1e-18], "b1": [5e-16, 2e-18]}
    return P, rows2, rows3, checks3, limit


def test_value_and_input_error():
    P, rows2, rows3, checks3, limit = data(swap={"F12": 2e-10}, chunk={"F12": (1e-9, 0.0, 0.0), "F10": (3e-10, 0.0, 0.0)})
    out = ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)
    assert out["outcome"] == "value", out
    base = dict(P)
    base["store b rel"] = (CHECKS2["union"][0], 0.0)
    r1 = ei_rule1.apply(base, E41, g2c_max=ei_rule2.G2C_NORM)
    assert out["V"] == r1["V"] and out["kappa"] == 2.0                 # 6e-16 / 3e-16
    vx = out["V variants"]
    e_in = abs(vx["swap"] - r1["V"]) + 2.0 * (abs(vx["b1 chunk"] - r1["V"]) + 2 * abs(out["dF10"]))
    assert abs(out["dF10"] - 3e-10) < 1e-15
    assert abs(out["e_in"] - e_in) < 1e-18 and abs(out["u"] - (r1["u"] + e_in)) < 1e-15
    assert abs(out["V"] - limit) < out["u"]


def test_kappa_is_at_least_one():
    P, rows2, rows3, checks3, _ = data(d_chunk=2e-15)
    out = ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)
    assert out["kappa"] == 1.0 and out["e_in"] == 0.0 and out["outcome"] == "value"


def test_guards_stop_the_rule():
    P, rows2, rows3, checks3, _ = data(chunk={"F12": (1e-3, 0.0, 0.0)})
    assert ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)["outcome"] == "no value: G9 input error failed"
    P, rows2, rows3, checks3, _ = data(d_chunk=0.0)                    # the regrouping did not change b: no calibration
    assert "G10 second store" in ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)["outcome"]
    P, rows2, rows3, checks3, _ = data(d_chunk=1e-18)                  # kappa 600 > 100
    assert "G10 second store" in ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)["outcome"]
    P, rows2, rows3, checks3, _ = data()
    checks3["b1"] = [2e-14, 1e-18]
    assert "G10 second store" in ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)["outcome"]
    P, rows2, rows3, checks3, _ = data()
    rows3["F11"]["d"][0] += 1e-9
    assert "G0 re-solve" in ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)["outcome"]
    P, rows2, rows3, checks3, _ = data()
    del rows3["G12"]
    assert ei_rule3.apply(P, rows2, CHECKS2, rows3, checks3, E41)["outcome"] == "no value: a point or a check is missing"
