"""R3c (blind checker), run 22: rule EV-2 (helium/checks/r3c/ev_rule2.py, NOTES.md 8al) on made-up points only (no helium
value): the value and u when every guard passes; no value when the unseen check point at Omega 16 is off, when G3's looser limit
at Omega 14 is exceeded, or when a point is missing."""
import copy
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import ev_rule2  # noqa: E402
import pyp16_ev  # noqa: E402
import ev_rule1  # noqa: E402
from test_r3c_ev_rule1 import E4  # noqa: E402

DD, DR3 = 0.004, -0.005


def _point(v):
    """A made-up point obeying dMQ = -k <Q> + dQ (as dq_pol.assemble makes them); E_v varies through dQ_7 (coefficient
    (E^2 + 2 E4)/4 = 1/4 at E = -2, E4 = -1.5)."""
    vals = {}
    for i, key in pyp16_ev.EQ_KEY.items():
        dq = {1: 2 * 3.141592653589793 * DD, 9: DR3, 7: v}.get(i, 0.0)
        Q = 1.0 + i
        vals[str(i)] = {"key": key, "Q": Q, "dQ": dq, "k": pyp16_ev.DEGREE[i], "dMQ": -pyp16_ev.DEGREE[i] * Q + dq}
    return {"E_rayleigh": "-2.0", "ov_quad": 1e-14, "values": vals}


def _inputs(series):
    P = {om: _point(v) for om, v in zip(ev_rule2.OMEGAS, series)}
    refs_q = {om: {key: 1.0 + i for i, key in pyp16_ev.EQ_KEY.items()} for om in ev_rule2.OMEGAS}
    refs_m5 = {om: (DD, DR3) for om in ev_rule2.OMEGAS}
    return P, refs_q, refs_m5, {om: E4 for om in ev_rule2.OMEGAS}


def _all(series=(1.0, 1.1, 1.11, 1.111), v16=1.1111, f12=1.11 + 1e-7):
    P, refs_q, refs_m5, E4s = _inputs(list(series))
    args = dict(P=P, fine8=_point(series[0] + 1e-7), fine12=_point(f12), probe14=_point(series[3] + 1e-9),
                p16=_point(v16), E4=E4s, E4fine8=E4, E4fine12=E4, E4_16=E4, refs_m5=refs_m5, refs_q=refs_q)
    return args


def test_value_and_u_when_guards_pass():
    r = ev_rule2.apply(**_all())
    assert r["outcome"] == "value", r
    assert abs(r["V"] - ev_rule1.ev_value(_point(1.111), E4)) < 1e-12
    u = 0.25 * (2 * 0.001 + 1e-7 + 1e-9)
    assert abs(r["u"] - u) < 1e-12


def test_no_value_when_check_point_16_is_off():
    r = ev_rule2.apply(**_all(v16=1.111 + 0.01))
    assert r["outcome"] == "no value" and "G6" in r["why"]


def test_g3_limits_and_missing_points():
    a = _all()
    P = copy.deepcopy(a["P"])
    P[14]["values"]["1"]["dQ"] *= 1 + 1e-7          # inside the Omega 14 limit 5e-7
    a2 = dict(a, P=P)
    assert ev_rule2.apply(**a2)["outcome"] == "value"
    P[14]["values"]["1"]["dQ"] *= 1 + 1e-6          # outside it
    assert "G3" in ev_rule2.apply(**dict(a, P=P))["why"]
    P = copy.deepcopy(a["P"])
    P[12]["values"]["9"]["dQ"] *= 1 + 1e-8          # Omega 12 keeps 1e-9 (dMQ not updated: G3 reads dQ)
    assert "G3" in ev_rule2.apply(**dict(a, P=P))["why"]
    assert "missing" in ev_rule2.apply(**dict(a, p16=None))["why"]
    assert pyp16_ev.DEGREE[9] == 3
