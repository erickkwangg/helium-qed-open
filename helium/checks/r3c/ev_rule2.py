"""R3c (blind checker), run 22: rule EV-2 (NOTES.md 8al) for E_v of helium 2³S (PYP16 = arXiv:1610.04060v1, eq. label `Ev`),
units m alpha^6 per unit m/M, applied as written. EV-2 is EV-1 (ev_rule1.py) with: G2 for the unprobed points only; G3's limit at
Omega 14 = 5e-7 relative; G4 at Omega 14 replaced by its effect on E_v (<= u0/10); new points Omega 16 'std' (G6: |E_v(16) -
E_v(14)| <= u0/2) and Omega 12 'fine' (G7: |E_v(12 fine) - E_v(12 std)| <= u0/2); u's quadrature term = the larger fine - std
difference (Omega 8, 12). An estimate; nothing is compared.

    python helium/checks/r3c/ev_rule2.py   (-> out/ev_rule2.json)
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import ev_rule1  # noqa: E402
import pyp16_ev  # noqa: E402

OMEGAS = ev_rule1.OMEGAS
G2_TOL, G4_TOL = 1e-10, 1e-10
G3_TOL = {10: 1e-9, 12: 1e-9, 14: 5e-7}


def ev_with_refs(point, E4, refs_q):
    """E_v at a point with run 1's <Q_i> in the -k_i <Q_i> terms (dQ_i unchanged)."""
    E = float(point["E_rayleigh"])
    c = pyp16_ev.ev_coeffs(2, E, E4)
    tot = 0.0
    for i, v in point["values"].items():
        tot += float(c[int(i)]) * (-v["k"] * refs_q[v["key"]] + v["dQ"])
    return tot


def apply(P, fine8, fine12, probe14, p16, E4, E4fine8, E4fine12, E4_16, refs_m5, refs_q):
    guards = {}
    missing = [om for om in OMEGAS if om not in P] + [n for n, v in (("8 fine", fine8), ("12 fine", fine12),
                                                                    ("probe 14", probe14), ("16", p16)) if v is None]
    if missing:
        return {"outcome": "no value", "why": f"missing points {missing}", "guards": guards}
    ev = {om: ev_rule1.ev_value(P[om], E4[om]) for om in OMEGAS}
    s = [ev[10] - ev[8], ev[12] - ev[10], ev[14] - ev[12]]
    guards["G1"] = abs(s[0]) > abs(s[1]) > abs(s[2])
    ovs = {om: abs(P[om]["ov_quad"]) for om in OMEGAS}
    ovs["8 fine"], ovs["12 fine"] = abs(fine8["ov_quad"]), abs(fine12["ov_quad"])
    guards["G2"] = max(ovs.values()) <= G2_TOL
    g3 = {}
    for om in (10, 12, 14):
        dD, dR3 = refs_m5[om]
        v = P[om]["values"]
        g3[om] = (v["1"]["dQ"] / (2 * math.pi * dD) - 1, v["9"]["dQ"] / dR3 - 1)
    guards["G3"] = all(abs(a) <= G3_TOL[om] and abs(b) <= G3_TOL[om] for om, (a, b) in g3.items())
    g4 = {om: max(abs(v["Q"] / refs_q[om][v["key"]] - 1) for v in P[om]["values"].values()) for om in (8, 10, 12)}
    ev_fine8 = ev_rule1.ev_value(fine8, E4fine8)
    ev_fine12 = ev_rule1.ev_value(fine12, E4fine12)
    ev_probe = ev_rule1.ev_value(probe14, E4[14])
    probe_shift = abs(ev_probe - ev[14])
    u0 = 2 * abs(s[2]) + abs(ev_fine8 - ev[8]) + probe_shift
    g4_14 = abs(ev_with_refs(P[14], E4[14], refs_q[14]) - ev[14])
    guards["G4"] = all(x <= G4_TOL for x in g4.values()) and g4_14 <= u0 / 10
    guards["G5"] = probe_shift <= (u0 - probe_shift) / 10
    ev16 = ev_rule1.ev_value(p16, E4_16)
    guards["G6"] = abs(ev16 - ev[14]) <= u0 / 2
    guards["G7"] = abs(ev_fine12 - ev[12]) <= u0 / 2
    quad = max(abs(ev_fine8 - ev[8]), abs(ev_fine12 - ev[12]))
    u = 2 * abs(s[2]) + quad + probe_shift
    notes = {"E_v": ev, "steps": s, "E_v(16)": ev16, "E_v(16) - E_v(14)": ev16 - ev[14],
             "fine - std (8, 12)": [ev_fine8 - ev[8], ev_fine12 - ev[12]], "probe shift": probe_shift, "u0": u0,
             "overlaps": ovs, "G3 rel": g3, "G4 worst rel (8, 10, 12)": g4, "G4 effect on E_v(14)": g4_14}
    out = {"guards": guards, "notes": notes}
    if all(guards.values()):
        out.update({"outcome": "value", "V": ev[14], "u": u,
                    "u_parts": {"2|s14|": 2 * abs(s[2]), "quadrature": quad, "probe": probe_shift}})
    else:
        out.update({"outcome": "no value", "why": [k for k, ok in guards.items() if not ok]})
    return out


def main():
    ld = ev_rule1._load
    P = {om: ld(f"dq_point_{om}_std.json") for om in OMEGAS}
    P = {k: v for k, v in P.items() if v is not None}
    E4, refs_q, refs_m5 = {}, {}, {}
    for om in OMEGAS:
        e = ld(f"eq_single_{om}_std.json")
        E4[om] = e["E4"]
        q = dict(e["values"])
        q.update(e["delta"])
        refs_q[om] = q
        m = ld(f"m5r_point_{om}_std.json")
        refs_m5[om] = (m["values"]["dD"], m["values"]["dR3"])
    res = apply(P, ld("dq_point_8_fine.json"), ld("dq_point_12_fine.json"), ld("dq_probe_14_1.json"),
                ld("dq_point_16_std.json"), E4, ld("eq_single_8_fine.json")["E4"], ld("eq_single_12_fine.json")["E4"],
                ld("eq_single_16_std.json")["E4"], refs_m5, refs_q)
    if res.get("outcome") == "value":
        p14 = P[14]["values"]
        res["dMQ(14)"] = {i: v["dMQ"] for i, v in p14.items()}
        res["dQ(14)"] = {i: v["dQ"] for i, v in p14.items()}
        res["Q(14)"] = {i: v["Q"] for i, v in p14.items()}
    res["how"] = "rule EV-2, NOTES.md 8al; E_v of PYP16 (eq. label Ev) for 2³S, m alpha^6 per unit m/M; an estimate"
    with open(os.path.join(OUT, "ev_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    print(json.dumps({k: v for k, v in res.items() if k not in ("dMQ(14)", "dQ(14)", "Q(14)")}, indent=1, default=str))
    return res


if __name__ == "__main__":
    main()
