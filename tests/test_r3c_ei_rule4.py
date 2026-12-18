"""R3c (blind checker), run 33: rule EI-4's arithmetic (ei_rule4.apply, NOTES.md 8cc) on made-up points (those of
tests/test_r3c_ei_rule1.py): its value is EI-1's formula, its input error is the swap's change plus the larger of the two
regroupings' changes (with the psi-direction allowance), and its guards stop it. No helium number."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import ei_rule1  # noqa: E402
import ei_rule2  # noqa: E402
import ei_rule4  # noqa: E402
from test_r3c_ei_rule1 import A, B, E41, made_up  # noqa: E402

CHECKS2 = {"union": [6e-16, 2e-18], "S12": [8e-12, 1.3e-11]}


def data(shift=None):
    """shift: chunk -> name -> (b1', b', both) shifts of that point."""
    P, limit = made_up(F13=(A + B / 169, 1e-5))
    rows2 = {k: {"d": [P[k][0]] * 4} for k in list(ei_rule2.RESOLVE) + ["S12_R10"]}
    regroup = {}
    for c in ei_rule4.CHUNKS:
        rows = {k: {"d": [P[k][0]] * 4} for k in ei_rule2.RESOLVE}
        for k, xs in (shift or {}).get(c, {}).items():
            rows[k]["d"] = [P[k][0]] + [P[k][0] + x for x in xs]
        regroup[c] = {"rows": rows, "checks": {"b": [1.4e-12, 1.6e-9], "b1": [8.6e-13, 4.6e-11]}}
    return P, rows2, regroup, limit


def test_value_and_input_error():
    P, rows2, regroup, limit = data({1000: {"F12": (-2e-9, 4e-10, -4e-10)}, 1250: {"F12": (1e-9, 0.0, 0.0),
                                                                                  "F10": (0.0, 5e-11, 0.0)}})
    out = ei_rule4.apply(P, rows2, CHECKS2, regroup, E41)
    assert out["outcome"] == "value", out
    base = dict(P)
    base["store b rel"] = (CHECKS2["union"][0], 0.0)
    r1 = ei_rule1.apply(base, E41, g2c_max=ei_rule2.G2C_NORM)
    assert out["V"] == r1["V"]
    e = {}
    for c in ei_rule4.CHUNKS:
        vs = out["V variants"][c]
        rows = regroup[c]["rows"]
        d10 = max(abs(rows["F10"]["d"][i] - rows["F10"]["d"][0]) for i in (1, 2, 3))
        e[c] = max(abs(x - r1["V"]) for x in vs.values()) + 2 * d10
    assert e[1000] > 0 and e[1250] > 0
    e_in = abs(out["V variants"]["swap"] - r1["V"]) + max(e.values())
    assert abs(out["e_in"] - e_in) < 1e-18 and abs(out["u"] - (r1["u"] + e_in)) < 1e-15
    assert abs(out["V"] - limit) < out["u"]


def test_guards_stop_the_rule():
    P, rows2, regroup, _ = data({1250: {"F12": (1e-3, 0.0, 0.0)}})
    assert ei_rule4.apply(P, rows2, CHECKS2, regroup, E41)["outcome"] == "no value: G9 input error failed"
    P, rows2, regroup, _ = data()
    regroup[1250]["checks"]["b"] = [2e-11, 1e-9]
    assert "G10 regrouped stores" in ei_rule4.apply(P, rows2, CHECKS2, regroup, E41)["outcome"]
    P, rows2, regroup, _ = data()
    regroup[1000]["checks"]["b"] = [1e-12, 2e-8]
    assert "G10 regrouped stores" in ei_rule4.apply(P, rows2, CHECKS2, regroup, E41)["outcome"]
    P, rows2, regroup, _ = data()
    regroup[1250]["rows"]["F9"]["d"][0] += 1e-9
    assert "G0 re-solve" in ei_rule4.apply(P, rows2, CHECKS2, regroup, E41)["outcome"]
    P, rows2, regroup, _ = data()
    del regroup[1250]
    assert ei_rule4.apply(P, rows2, CHECKS2, regroup, E41)["outcome"] == "no value: a point or a check is missing"
