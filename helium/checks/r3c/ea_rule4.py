"""R3c (blind checker), run 6: apply rule EA-4 (NOTES.md section 4m) to the points of E'_A.

The rule was fixed and pushed (commit fd24eb8, 2026-12-16 22:30:20 UTC) before any conditioned solve was made.
EA-3's points stay as they are (ea_rule3.py reads them); E14 is replaced by E14(tau*), the solve on the
pivoted-Cholesky subset of its response basis (ea_cond.py). This script only implements the rule; it reads no
published or lead value.

Run from the repository root:  python helium/checks/r3c/ea_rule4.py
Reads helium/checks/r3c/out/easep_*.json and out/eacond_*.json, prints the guards and the outcome, and writes
helium/checks/r3c/out/ea_rule4.json. Every number is an estimate (long-double quadrature on variational wave
functions, solved in 320-bit arb).
"""
import json
import os

import ea_rule3 as r3

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
TAUS = (1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14)
G0_MAX = 1e-9               # recomputed plain E12 against run 5's
G8_FLOOR = 1e-7             # E12's own noise level, added to the truncation estimate in G8
COND = {"E12": f"eacond_single_12_R8{r3.D4}_ladder4.json", "E14": f"eacond_single_14_R8{r3.D4}_ladder4.json"}
USED3 = ["A", "B", "C", "E12", "D3_l4", "D3_l3", "D2_l3", "S10_0", "S12_0"]   # EA-3's points, E14 left out


def by_tau(rows):
    """tau -> (value, largest noise shift) from the rows of an ea_cond.py output."""
    return {float(r["tau"]): (r["E'_A"], max(abs(s) for s in r["noise shifts"])) for r in rows}


def apply(pts, c12, c14):
    """Rule EA-4. pts: name -> (value, noise shift, <psi|h>) for EA-3's points (E14 only for <psi|h>);
    c12, c14: tau -> (value, noise shift) of the conditioned solves (tau 0 is the plain solve)."""
    out = {"missing": [k for k in USED3 + ["E14"] if k not in pts]}
    if out["missing"] or not c12 or not c14:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {k: pts[k][0] for k in pts}
    g = {}
    g["G0 same b"] = 0.0 in c12 and abs(c12[0.0][0] - v["E12"]) <= G0_MAX
    passing = [t for t in TAUS if t in c14 and c14[t][1] <= r3.G1_MAX]
    tau_s = min(passing) if passing else None
    up = TAUS[TAUS.index(tau_s) - 1] if tau_s is not None and tau_s != max(TAUS) else None   # 10 tau*
    g["G1' rounding"] = up is not None and up in c14 and tau_s in c12 and up in c12
    g["G1 rounding (EA-3 points)"] = all(pts[k][1] <= r3.G1_MAX for k in USED3)
    g["G2 first order"] = all(abs(pts[k][2] - r3.E4) <= r3.G2_MAX for k in USED3 + ["E14"])
    d3 = v["D3_l3"] - v["D2_l3"]
    d4 = v["A"] - v["D3_l4"]
    dg = v["C"] - v["A"]
    g["G3 monotone"] = d4 <= r3.G3_TOL and dg <= r3.G3_TOL
    r_d = d4 / d3 if d3 != 0 else float("inf")
    g["G4 depth ratio"] = 0 < r_d < r3.R_MAX
    dq = v["B"] - v["A"]
    g["G6 quadrature"] = abs(dq) <= r3.G6_MAX
    X = (v["E12"] - v["S12_0"]) - (v["A"] - v["S10_0"])
    g["G7 additivity"] = abs(X) <= r3.G7_MAX
    out.update({"tau*": tau_s, "d3": d3, "d4": d4, "r_d": r_d, "dg": dg, "dq": dq, "X": X})
    if not g["G1' rounding"]:
        out["guards"] = g
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    e14 = c14[tau_s][0]
    s1 = v["E12"] - v["A"]
    s2 = e14 - v["E12"]
    r_psi = s2 / s1 if s1 != 0 else float("inf")
    g["G5 psi ratio"] = (s1 * s2 > 0) and r_psi < r3.R_MAX
    cut12 = abs(c12[tau_s][0] - c12[0.0][0])
    est12 = 2 * abs(c12[tau_s][0] - c12[up][0])
    g["G8 truncation"] = cut12 <= est12 + G8_FLOOR
    t14 = 2 * abs(e14 - c14[up][0])
    out.update({"E14(tau*)": e14, "s1": s1, "s2": s2, "r_psi": r_psi, "E12 truncation measured": cut12,
                "E12 truncation estimate": est12, "t14": t14, "guards": g})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out

    def value(e):
        s = e - v["E12"]
        r = s / s1
        return e + dg + d4 * r_d / (1 - r_d) + s * r / (1 - r), s * r / (1 - r)

    T_d = d4 * r_d / (1 - r_d)
    V, T_psi = value(e14)
    trunc = abs(value(e14 - t14)[0] - V)
    d_noise = max(pts["A"][1], pts["C"][1], pts["E12"][1], c14[tau_s][1])
    parts = {"psi: 2|s2| + |T_psi|": 2 * abs(s2) + abs(T_psi), "depth: 2|d4| + |T_d|": 2 * abs(d4) + abs(T_d),
             "degree: 2|dg|": 2 * abs(dg), "quadrature |dq|": abs(dq), "additivity |X|": abs(X),
             "d_noise": d_noise, "truncation": trunc}
    u = sum(parts.values())
    out.update({"T_d": T_d, "T_psi": T_psi, "V": V, "u": u, "u parts": parts, "check E16": "not computed yet"})
    out["outcome"] = "value"
    return out


def main():
    pts, shown = {}, {}
    for k in USED3 + ["E14"]:
        path = os.path.join(OUT, f"easep_{r3.FILES[k]}.json")
        if os.path.exists(path):
            with open(path) as fh:
                pts[k] = r3.point(json.load(fh))
            shown[k] = {"file": f"out/easep_{r3.FILES[k]}.json", "E'_A": pts[k][0], "noise shift": pts[k][1]}
    cond = {}
    for k, f in COND.items():
        path = os.path.join(OUT, f)
        if os.path.exists(path):
            with open(path) as fh:
                cond[k] = by_tau(json.load(fh)["rows"])
    res = apply(pts, cond.get("E12"), cond.get("E14"))
    res = {"rule": "EA-4 (NOTES.md 4m; pushed fd24eb8, 22:30:20 UTC)", "points": shown,
           "conditioned": {k: {str(t): list(x) for t, x in c.items()} for k, c in cond.items()}, **res}
    print(json.dumps(res, indent=1))
    with open(os.path.join(OUT, "ea_rule4.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
