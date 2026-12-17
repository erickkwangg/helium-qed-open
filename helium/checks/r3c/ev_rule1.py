"""R3c (blind checker), run 22: rule EV-1 (NOTES.md 8ak) for E_v of helium 2³S (PYP16 = arXiv:1610.04060v1, eq. label `Ev`),
units m alpha^6 per unit m/M, applied as written. Points from dq_pol.py; E^(4) and <Q_i> references from run 1
(out/eq_single_*); dD and dR3 references from rule MR5-1's points (out/m5r_point_*_std.json). An estimate; nothing is compared.

    python helium/checks/r3c/ev_rule1.py   (-> out/ev_rule1.json)
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import pyp16_ev  # noqa: E402

OMEGAS = (8, 10, 12, 14)
G2_TOL, G3_TOL, G4_TOL = 1e-10, 1e-9, 1e-10


def ev_value(point, E4):
    """E_v = sum_i c_i delta_M <Q_i> at one point (c_i at Z = 2, the point's E and the given E^(4))."""
    E = float(point["E_rayleigh"])
    c = pyp16_ev.ev_coeffs(2, E, E4)
    return sum(float(c[int(i)]) * v["dMQ"] for i, v in point["values"].items())


def apply(P, fine8, probe14, E4, E4fine, refs_m5, refs_q):
    """P: Omega -> std point; E4: Omega -> run 1's E^(4); refs_m5: Omega -> (dD, dR3); refs_q: Omega -> {key: <Q>}."""
    guards, notes = {}, {}
    missing = [om for om in OMEGAS if om not in P] + (["8 fine"] if fine8 is None else []) + \
        (["probe 14"] if probe14 is None else [])
    if missing:
        return {"outcome": "no value", "why": f"missing points {missing}", "guards": guards}
    ev = {om: ev_value(P[om], E4[om]) for om in OMEGAS}
    s = [ev[10] - ev[8], ev[12] - ev[10], ev[14] - ev[12]]
    guards["G1"] = abs(s[0]) > abs(s[1]) > abs(s[2])
    ovs = {om: abs(P[om]["ov_quad"]) for om in OMEGAS}
    ovs["8 fine"], ovs["probe 14"] = abs(fine8["ov_quad"]), abs(probe14["ov_quad"])
    guards["G2"] = max(ovs.values()) <= G2_TOL
    g3 = {}
    for om in (10, 12, 14):
        dD, dR3 = refs_m5[om]
        v = P[om]["values"]
        g3[om] = (v["1"]["dQ"] / (2 * math.pi * dD) - 1, v["9"]["dQ"] / dR3 - 1)
    guards["G3"] = all(abs(a) <= G3_TOL and abs(b) <= G3_TOL for a, b in g3.values())
    g4 = {}
    for om in OMEGAS:
        g4[om] = max(abs(v["Q"] / refs_q[om][v["key"]] - 1) for v in P[om]["values"].values())
    guards["G4"] = all(x <= G4_TOL for x in g4.values())
    ev_fine = ev_value(fine8, E4fine)
    ev_probe = ev_value(probe14, E4[14])
    u0 = 2 * abs(s[2]) + abs(ev_fine - ev[8])
    probe_shift = abs(ev_probe - ev[14])
    guards["G5"] = probe_shift <= u0 / 10
    u = u0 + probe_shift
    notes.update({"E_v": ev, "steps": s, "E_v(8 fine) - E_v(8 std)": ev_fine - ev[8], "probe shift": probe_shift,
                  "overlaps": ovs, "G3 rel (dQ1/2pi dD - 1, dQ9/dR3 - 1)": g3, "G4 worst rel": g4})
    out = {"guards": guards, "notes": notes}
    if all(guards.values()):
        out.update({"outcome": "value", "V": ev[14], "u": u,
                    "u_parts": {"2|s14|": 2 * abs(s[2]), "fine": abs(ev_fine - ev[8]), "probe": probe_shift}})
    else:
        out.update({"outcome": "no value", "why": [k for k, ok in guards.items() if not ok]})
    return out


def _load(name):
    p = os.path.join(OUT, name)
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)


def main():
    P = {om: _load(f"dq_point_{om}_std.json") for om in OMEGAS}
    P = {k: v for k, v in P.items() if v is not None}
    fine8, probe14 = _load("dq_point_8_fine.json"), _load("dq_probe_14_1.json")
    E4, refs_q, refs_m5 = {}, {}, {}
    for om in OMEGAS:
        e = _load(f"eq_single_{om}_std.json")
        E4[om] = e["E4"]
        q = dict(e["values"])
        q.update(e["delta"])
        refs_q[om] = q
        m = _load(f"m5r_point_{om}_std.json")
        refs_m5[om] = (m["values"]["dD"], m["values"]["dR3"])
    E4fine = _load("eq_single_8_fine.json")["E4"]
    res = apply(P, fine8, probe14, E4, E4fine, refs_m5, refs_q)
    if res.get("outcome") == "value":
        p14 = P[14]["values"]
        res["dMQ(14)"] = {i: v["dMQ"] for i, v in p14.items()}
        res["dQ(14)"] = {i: v["dQ"] for i, v in p14.items()}
    res["how"] = "rule EV-1, NOTES.md 8ak; E_v of PYP16 (eq. label Ev) for 2³S, m alpha^6 per unit m/M; an estimate"
    with open(os.path.join(OUT, "ev_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    print(json.dumps(res, indent=1, default=str))
    return res


if __name__ == "__main__":
    main()
