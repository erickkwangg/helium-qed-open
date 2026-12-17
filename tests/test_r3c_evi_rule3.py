"""R3c run 23: evi_rule3.py (rule EVI-3, NOTES.md 8ar) on made-up points: the value, u, and the new or changed guards."""
import copy
import os
import sys

import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, HERE)

import evi_rule3  # noqa: E402
from test_r3c_evi_rule1 import _points  # noqa: E402


def _all():
    pv, pe, e1 = _points()
    f14 = copy.deepcopy(pv[(14, "std")])
    for k in f14["values"]:
        f14["values"][k] += 1e-12
    p14 = {s: copy.deepcopy(pv[(14, "std")]) for s in (1, 2)}
    p14[1]["values"]["Q40"] += 1e-11
    p14[2]["values"]["Q40"] -= 3e-11
    p12 = copy.deepcopy(pv[(12, "std")])
    p12["values"]["Q40"] += 2e-11
    return pv, pe, e1, f14, p14, p12


def test_value_and_u():
    pv, pe, e1, f14, p14, p12 = _all()
    res = evi_rule3.apply(pv, pe, e1, f14, p14, p12)
    assert all(res["guards"].values()), res["guards"]
    v = res["E_vi"]
    assert res["value"] == v["14_std"]
    quadd = max(abs(v["8_fine"] - v["8_std"]), abs(v["12_fine"] - v["12_std"]), abs(res["fine_star_minus_std_14"]))
    u = 2 * abs(v["14_std"] - v["12_std"]) + quadd + max(abs(x) for x in res["probe_shifts_14"].values()) \
        + res["dME4_term_u"]
    assert abs(res["u"] - u) < 1e-15


@pytest.mark.parametrize("breaker", ["missing", "G3_effect", "G3_rel12", "G7", "G9"])
def test_guards_can_fail(breaker):
    pv, pe, e1, f14, p14, p12 = _all()
    if breaker == "missing":
        p14[2] = None
    elif breaker == "G3_effect":
        p14[2]["line"]["Q31_formB"] += 1.0
    elif breaker == "G3_rel12":
        pv[(12, "std")]["line"]["Q31_formB"] *= 1 + 3e-9
    elif breaker == "G7":
        p14[2]["values"]["Q40"] += 1.0
    elif breaker == "G9":
        p12["values"]["Q40"] += 1.0
    res = evi_rule3.apply(pv, pe, e1, f14, p14, p12)
    assert res["value"] is None
    if breaker != "missing":
        assert not res["guards"][breaker.split("_")[0]]


def test_probe_rounding_of_q31_passes():
    """A relative A - B of 4e-9 at a probe (as EVI-2's probe showed) passes EVI-3's G3 (an effect limit there)."""
    pv, pe, e1, f14, p14, p12 = _all()
    p14[1]["line"]["Q31_formB"] *= 1 + 4e-9
    assert evi_rule3.apply(pv, pe, e1, f14, p14, p12)["guards"]["G3"]
