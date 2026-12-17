"""R3c run 23: evi_rule2.py (rule EVI-2, NOTES.md 8ap) on made-up points: the value, u, and the new or changed guards."""
import copy
import os
import sys

import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, HERE)

import evi_rule2  # noqa: E402
from test_r3c_evi_rule1 import _points  # noqa: E402


def _all():
    pv, pe, e1 = _points()
    f14 = copy.deepcopy(pv[(14, "std")])
    for k in f14["values"]:
        f14["values"][k] += 1e-12
    p14 = copy.deepcopy(pv[(14, "std")])
    p14["values"]["Q40"] += 1e-11
    return pv, pe, e1, f14, p14


def test_value_and_u():
    pv, pe, e1, f14, p14 = _all()
    res = evi_rule2.apply(pv, pe, e1, f14, p14)
    assert all(res["guards"].values()), res["guards"]
    v = res["E_vi"]
    assert res["value"] == v["14_std"]
    quadd = max(abs(v["8_fine"] - v["8_std"]), abs(v["12_fine"] - v["12_std"]), abs(res["fine_star_minus_std_14"]))
    u = 2 * abs(v["14_std"] - v["12_std"]) + quadd + abs(res["probe_shift_14"]) + res["dME4_term_u"]
    assert abs(res["u"] - u) < 1e-15
    assert res["probe_shift_14"] != 0 and res["fine_star_minus_std_14"] != 0


@pytest.mark.parametrize("breaker", ["missing_fine", "missing_probe", "G3_16", "G3_probe", "G7", "G8"])
def test_guards_can_fail(breaker):
    pv, pe, e1, f14, p14 = _all()
    if breaker == "missing_fine":
        f14 = None
    elif breaker == "missing_probe":
        p14 = None
    elif breaker == "G3_16":
        pv[(16, "std")]["line"]["Q31_formB"] += 1.0
    elif breaker == "G3_probe":
        p14["line"]["Q31_formB"] *= 1 + 1e-8
    elif breaker == "G7":
        p14["values"]["Q40"] += 1.0
    elif breaker == "G8":
        f14["values"]["Q40"] += 1.0
    res = evi_rule2.apply(pv, pe, e1, f14, p14)
    assert res["value"] is None
    if not breaker.startswith("missing"):
        assert not res["guards"][breaker.split("_")[0]]


def test_g3_at_16_is_an_effect_limit():
    """A relative A - B difference of 3e-8 at Omega = 16 (as EVI-1 saw) passes EVI-2's G3; at Omega = 14 it would not."""
    pv, pe, e1, f14, p14 = _all()
    pv[(16, "std")]["line"]["Q31_formB"] *= 1 + 3e-8
    assert evi_rule2.apply(pv, pe, e1, f14, p14)["guards"]["G3"]
    pv[(14, "std")]["line"]["Q31_formB"] *= 1 + 3e-8
    assert not evi_rule2.apply(pv, pe, e1, f14, p14)["guards"]["G3"]
