"""R3c run 23: evi_rule1.py (rule EVI-1, NOTES.md 8ao) on made-up points: the assembly, the value and u, and each guard."""
import copy
import os
import sys

import pytest
import sympy as sp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "r3c"))

import evi_rule1  # noqa: E402
import pyp16_ev  # noqa: E402

OLD_KEYS = {i: pyp16_ev.EQ_KEY[i] for i in evi_rule1.OLD}


def _q(i, o):  # made-up <Q_i> at basis size o, converging geometrically
    return 0.1 * i + 0.01 * (1 + i % 3) * 0.25 ** ((o - 8) / 2)


def _points(fine_shift=1e-9):
    pv, pe = {}, {}
    for o in evi_rule1.STD:
        for q in ("std", "fine"):
            if q == "fine" and o not in evi_rule1.FINE:
                continue
            sh = fine_shift if q == "fine" else 0.0
            E = -2.17 - 1e-3 * 0.25 ** ((o - 8) / 2)
            vals = {f"Q{i}": _q(i, o) + sh for i in range(32, 51)}
            for i, k in evi_rule1.BYPARTS.items():
                vals[k] = vals[f"Q{i}"] - (0.5 if i == 36 else 0.0)
            line = {"Q31": _q(31, o) + sh, "Q31_formB": _q(31, o) + sh, "B36": 0.5}
            pv[(o, q)] = {"E_cache": repr(E), "values": vals, "line": line, "norm_quad_over_exact": 1.0}
            ev = {"E": E, "E4": -2.16 + 1e-4 * 0.25 ** ((o - 8) / 2), "values": {}, "delta": {}}
            for i, k in OLD_KEYS.items():
                (ev["delta"] if k in evi_rule1.DELTA_KEYS else ev["values"])[k] = _q(i, o) + sh
            pe[(o, q)] = ev
    e1 = {o: pv[(o, "std")]["values"]["Q33"] for o in (8, 10, 12, 14)}
    return pv, pe, e1


def test_assembly_matches_direct_sum():
    pv, pe, _ = _points()
    r = evi_rule1.at_point(pv[(12, "std")], pe[(12, "std")])
    E, E4 = float(pv[(12, "std")]["E_cache"]), pe[(12, "std")]["E4"]
    dME = -E + _q(33, 12)
    sub = {pyp16_ev.Z: 2, pyp16_ev.E: E, pyp16_ev.E4: E4, pyp16_ev.dME: dME, pyp16_ev.dME4: evi_rule1.DME4}
    direct = pyp16_ev.EVI_CONST.subs(sub) + sum(c.subs(sub) * _q(i, 12) for i, c in pyp16_ev.EVI.items())
    assert abs(r["E_vi"] - float(direct)) < 1e-12
    # spot check one coefficient by hand: Q34 has -3/2 E Z
    assert abs(r["coef"][34] - (-1.5 * E * 2)) < 1e-14
    assert abs(r["const"] - float(sp.Rational(-3, 2) * E ** 3 - 3 * E * E4 - 2 * E ** 2 * dME)) < 1e-12


def test_value_and_u():
    pv, pe, e1 = _points()
    res = evi_rule1.apply(pv, pe, e1)
    assert all(res["guards"].values()), res["guards"]
    v = res["E_vi"]
    assert res["value"] == v["14_std"]
    u = 2 * abs(v["14_std"] - v["12_std"]) + max(abs(v["8_fine"] - v["8_std"]), abs(v["12_fine"] - v["12_std"])) \
        + abs(pe[(14, "std")]["values"]["1/r"] / 2) * evi_rule1.U_DME4
    assert abs(res["u"] - u) < 1e-15


@pytest.mark.parametrize("breaker", ["missing", "G1", "G2", "G3", "G4", "G5", "G6", "G0"])
def test_each_guard_can_fail(breaker):
    pv, pe, e1 = _points()
    pv, pe = copy.deepcopy(pv), copy.deepcopy(pe)
    if breaker == "missing":
        del pv[(12, "fine")]
    elif breaker == "G1":
        for i in range(32, 51):
            pv[(14, "std")]["values"][f"Q{i}"] += 1e-2
    elif breaker == "G2":
        e1[10] += 1e-8
    elif breaker == "G3":
        pv[(8, "fine")]["line"]["Q31_formB"] *= 1 + 1e-8
    elif breaker == "G4":
        pv[(14, "std")]["values"]["bp32"] += 1.0
    elif breaker == "G5":
        for i in range(32, 51):
            pv[(16, "std")]["values"][f"Q{i}"] += 1e-3
    elif breaker == "G6":
        pv[(10, "std")]["norm_quad_over_exact"] = 1 + 1e-9
    elif breaker == "G0":
        pe[(10, "std")]["E"] += 1e-12
    res = evi_rule1.apply(pv, pe, e1)
    assert res["value"] is None
    if breaker != "missing":
        assert not res["guards"][breaker]
