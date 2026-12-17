"""R3c (blind checker), run 22: rule EV-1 (helium/checks/r3c/ev_rule1.py, NOTES.md 8ak) on made-up points only (no helium
value): the value and u when every guard passes; no value when the steps do not shrink, when G3 fails, or when a point is
missing."""
import copy
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ev_rule1  # noqa: E402
import pyp16_ev  # noqa: E402

E = -2.0
E4 = -1.5


def _point(q9_dmq, dD=0.004, dR3=-0.005, ov=1e-14):
    vals = {}
    for i, key in pyp16_ev.EQ_KEY.items():
        vals[str(i)] = {"key": key, "Q": 1.0 + i, "dQ": 0.0, "dMQ": 0.0, "k": pyp16_ev.DEGREE[i]}
    vals["1"]["dQ"] = 2 * math.pi * dD
    vals["9"]["dQ"] = dR3
    vals["9"]["dMQ"] = q9_dmq
    return {"E_rayleigh": str(E), "ov_quad": ov, "values": vals}


def _inputs(series):
    P = {om: _point(v) for om, v in zip(ev_rule1.OMEGAS, series)}
    refs_q = {om: {key: 1.0 + i for i, key in pyp16_ev.EQ_KEY.items()} for om in ev_rule1.OMEGAS}
    refs_m5 = {om: (0.004, -0.005) for om in ev_rule1.OMEGAS}
    E4s = {om: E4 for om in ev_rule1.OMEGAS}
    return P, refs_q, refs_m5, E4s


def test_value_and_u_when_guards_pass():
    series = [1.0, 1.1, 1.11, 1.111]
    P, refs_q, refs_m5, E4s = _inputs(series)
    fine8 = _point(1.0 + 1e-7)
    probe = _point(1.111 + 1e-9)
    r = ev_rule1.apply(P, fine8, probe, E4s, E4, refs_m5, refs_q)
    assert r["outcome"] == "value", r
    # only Q9 carries dMQ, with coefficient 7/8
    assert abs(r["V"] - 7 / 8 * 1.111) < 1e-12
    u = 2 * 7 / 8 * 0.001 + 7 / 8 * 1e-7 + 7 / 8 * 1e-9
    assert abs(r["u"] - u) < 1e-12


def test_no_value_when_steps_do_not_shrink():
    P, refs_q, refs_m5, E4s = _inputs([1.0, 1.1, 1.11, 1.13])
    r = ev_rule1.apply(P, _point(1.0), _point(1.13), E4s, E4, refs_m5, refs_q)
    assert r["outcome"] == "no value" and "G1" in r["why"]


def test_no_value_when_g3_fails_or_a_point_is_missing():
    P, refs_q, refs_m5, E4s = _inputs([1.0, 1.1, 1.11, 1.111])
    P2 = copy.deepcopy(P)
    P2[12]["values"]["9"]["dQ"] *= 1 + 1e-6
    r = ev_rule1.apply(P2, _point(1.0), _point(1.111), E4s, E4, refs_m5, refs_q)
    assert r["outcome"] == "no value" and "G3" in r["why"]
    del P[14]
    r = ev_rule1.apply(P, _point(1.0), _point(1.111), E4s, E4, refs_m5, refs_q)
    assert r["outcome"] == "no value" and "missing" in r["why"]
