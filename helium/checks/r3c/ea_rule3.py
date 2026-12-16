"""R3c (blind checker), run 5: apply rule EA-3 (NOTES.md section 4k) to the separate-bases points of E'_A.

The rule was fixed and pushed (commit 48c100e, 2026-12-16 21:24:09 UTC) before any of its new points was
started (21:24:21 UTC). This script only implements it; it reads no published or lead value.

Run from the repository root:  python helium/checks/r3c/ea_rule3.py
Reads helium/checks/r3c/out/easep_*.json, prints the points, the guards and the outcome, and writes
helium/checks/r3c/out/ea_rule3.json. Every number is an estimate (long-double quadrature on variational
wave functions, solved in 320-bit arb).
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
E4 = -2.16447799            # E^(4) of 2³S in m alpha^4, NOTES.md section 3 (run 1)
G1_MAX = 1e-6               # largest allowed noise shift (relative noise 1e-17 on b)
G2_MAX = 1e-5               # largest allowed |<psi|h> - E^(4)|
G3_TOL = 1e-9               # monotone steps may rise by at most this much
R_MAX = 0.9                 # no value if a ratio of steps is this large or larger
G6_MAX = 1e-6               # largest allowed quadrature change
G7_MAX = 5e-5               # largest allowed additivity defect X
KEY = "b (P06 form)"
D4 = "_deep10240_40960_163840_655360"
D3 = "_deep10240_40960_163840"
D2 = "_deep10240_40960"
FILES = {
    # new points of rule EA-3
    "A": f"single_10_R8{D4}_ladder4",
    "B": f"single_10_R8{D4}_ladder5",
    "C": f"single_10_R10{D4}_dc5_ladder4",
    "E12": f"single_12_R8{D4}_ladder4",
    "E14": f"single_14_R8{D4}_ladder4",
    "E16": f"single_16_R8{D4}_ladder4",          # the check; not used in the value
    # points of run 4 (NOTES.md 4i, 4j) that the rule names
    "D3_l4": f"single_10_R8{D3}_ladder4",
    "D3_l3": f"single_10_R8{D3}_ladder3",
    "D2_l3": f"single_10_R8{D2}_ladder3",
    "S10_0": "single_10_R8_ladder2",
    "S12_0": "single_12_R8_ladder2",
}
USED = ["A", "B", "C", "E12", "E14", "D3_l4", "D3_l3", "D2_l3", "S10_0", "S12_0"]


def point(d):
    """(value, largest noise shift, <psi|h>) of one stored point, P06 form only."""
    e = d["E'_A"]
    v = e[KEY]
    shift = max(abs(e[f"{KEY} noise{j}"] - v) for j in (0, 1))
    return v, shift, d["<psi|h> (first order, P06 form)"]


def apply(pts):
    """Rule EA-3 on a dict name -> (value, noise shift, <psi|h>). Returns a dict with the guards and, if they
    all pass, the value V and u."""
    out = {"missing": [k for k in USED if k not in pts]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: pts[k][0] for k in pts}
    g = {}
    g["G1 rounding"] = all(pts[k][1] <= G1_MAX for k in USED)
    g["G2 first order"] = all(abs(pts[k][2] - E4) <= G2_MAX for k in USED)
    d3 = v["D3_l3"] - v["D2_l3"]
    d4 = v["A"] - v["D3_l4"]
    dg = v["C"] - v["A"]
    g["G3 monotone"] = d4 <= G3_TOL and dg <= G3_TOL
    r_d = d4 / d3 if d3 != 0 else float("inf")
    g["G4 depth ratio"] = 0 < r_d < R_MAX
    s1 = v["E12"] - v["A"]
    s2 = v["E14"] - v["E12"]
    r_psi = s2 / s1 if s1 != 0 else float("inf")
    g["G5 psi ratio"] = (s1 * s2 > 0) and r_psi < R_MAX
    dq = v["B"] - v["A"]
    g["G6 quadrature"] = abs(dq) <= G6_MAX
    X = (v["E12"] - v["S12_0"]) - (v["A"] - v["S10_0"])
    g["G7 additivity"] = abs(X) <= G7_MAX
    out.update({"d3": d3, "d4": d4, "r_d": r_d, "dg": dg, "s1": s1, "s2": s2, "r_psi": r_psi, "dq": dq,
                "X": X, "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    T_d = d4 * r_d / (1 - r_d)
    T_psi = s2 * r_psi / (1 - r_psi)
    d_noise = max(pts[k][1] for k in USED)
    V = v["E14"] + dg + T_d + T_psi
    parts = {"psi: 2|s2| + |T_psi|": 2 * abs(s2) + abs(T_psi), "depth: 2|d4| + |T_d|": 2 * abs(d4) + abs(T_d),
             "degree: 2|dg|": 2 * abs(dg), "quadrature |dq|": abs(dq), "additivity |X|": abs(X),
             "d_noise": d_noise}
    u = sum(parts.values())
    out.update({"T_d": T_d, "T_psi": T_psi, "d_noise": d_noise, "V": V, "u": u, "u parts": parts})
    if "E16" in pts:
        pred = v["E14"] + s2 * r_psi
        out["check E16"] = {"E16": v["E16"], "predicted": pred, "difference": v["E16"] - pred,
                            "passes (|difference| <= u)": abs(v["E16"] - pred) <= u}
        if abs(v["E16"] - pred) > u:
            out["outcome"] = "value withdrawn: the check E16 fails"
            return out
    else:
        out["check E16"] = "not computed yet"
    out["outcome"] = "value"
    return out


def main():
    pts, shown = {}, {}
    for k, f in FILES.items():
        path = os.path.join(OUT, f"easep_{f}.json")
        if os.path.exists(path):
            with open(path) as fh:
                pts[k] = point(json.load(fh))
            shown[k] = {"file": f"out/easep_{f}.json", "E'_A": pts[k][0], "noise shift": pts[k][1],
                        "<psi|h>": pts[k][2]}
    res = apply(pts)
    res = {"rule": "EA-3 (NOTES.md 4k; pushed 48c100e, 21:24:09 UTC)", "points": shown, **res}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "ea_rule3.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
