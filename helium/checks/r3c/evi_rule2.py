"""R3c (blind checker), run 23: rule EVI-2 for E_vi of helium 2³S (NOTES.md 8ap), applied as written. Own code.

    python helium/checks/r3c/evi_rule2.py      (-> out/evi_rule2.json)

EVI-2 = EVI-1 (evi_rule1.py, NOTES.md 8ao), written knowing every EVI-1 point, with: G3 at the check point Omega = 16 as its effect
on E_vi (|c_31| |A - B| <= u/10; 1e-9 relative stays at every other point); two new points, unseen by any rule:
`evi_point.py 14 fine` (E_vi(14, fine*) takes the new <Q_i> from it and the 16 old ones from run 1's 14 'std' file, so
fine* - std is the quadrature shift of the new operators at Omega = 14) and `evi_point.py probe 14 1` (relative 1e-15 noise
on x); G7: the probe moves E_vi(14) by at most u0/10; G8: |E_vi(14, fine*) - E_vi(14, std)| <= u0/10 (u0 = EVI-1's u).
u = 2|E_vi(14) - E_vi(12)| + max(|fine - std| at Omega = 8, 12, and fine* - std at 14) + |probe shift| + (<Q7>/2) 1.0e-6.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import evi_rule1 as r1  # noqa: E402


def apply(points_vi, points_eq, mp_e1, fine14, probe14):
    res1 = r1.apply(points_vi, points_eq, mp_e1)
    res = {"rule": "EVI-2", "missing": list(res1["missing"])}
    if fine14 is None:
        res["missing"].append((14, "fine"))
    if probe14 is None:
        res["missing"].append((14, "probe"))
    if res["missing"]:
        res["value"] = None
        return res
    eq14 = points_eq[(14, "std")]
    v14 = res1["E_vi"]["14_std"]
    v14f = r1.at_point(fine14, eq14)["E_vi"]
    v14p = r1.at_point(probe14, eq14)["E_vi"]
    u0 = res1["u"]
    quadd = max(max(abs(x) for x in res1["fine_minus_std"].values()), abs(v14f - v14))
    u = 2 * res1["steps"]["14"] + quadd + abs(v14p - v14) + res1["dME4_term_u"]
    c31 = abs(r1.at_point(points_vi[(16, "std")], points_eq[(16, "std")])["coef"][31])
    l16 = points_vi[(16, "std")]["line"]
    g3_points = [p for p in points_vi if p[0] <= 14] + ["fine14", "probe14"]
    lines = {**{p: points_vi[p]["line"] for p in points_vi if p[0] <= 14}, "fine14": fine14["line"],
             "probe14": probe14["line"]}
    g = dict(res1["guards"])
    g["G3"] = (all(abs(lines[p]["Q31"] - lines[p]["Q31_formB"]) <= 1e-9 * abs(lines[p]["Q31"]) for p in g3_points)
               and c31 * abs(l16["Q31"] - l16["Q31_formB"]) <= u / 10)
    g["G4"] = res1["byparts_shift_14"] <= u / 2
    g["G5"] = abs(res1["omega16_minus_14"]) <= u / 2
    g["G7"] = abs(v14p - v14) <= u0 / 10
    g["G8"] = abs(v14f - v14) <= u0 / 10
    for k in ("E_vi", "steps", "fine_minus_std", "dME4_term_u", "byparts_shift_14", "omega16_minus_14", "Q33_minus_exact",
              "const_14", "dME_14", "terms_14"):
        res[k] = res1[k]
    res.update({"u0_evi1": u0, "E_vi_14_fine_star": v14f, "fine_star_minus_std_14": v14f - v14,
                "E_vi_14_probe": v14p, "probe_shift_14": v14p - v14,
                "Q31_AminusB_16_effect": c31 * abs(l16["Q31"] - l16["Q31_formB"]), "u": u, "guards": g})
    res["value"] = v14 if all(g.values()) else None
    return res


def main():
    pv, pe = {}, {}
    for o in r1.STD:
        for q in ("std", "fine"):
            if q == "fine" and o not in r1.FINE:
                continue
            try:
                pv[(o, q)] = r1._load(f"vi_point_{o}_{q}.json")
                pe[(o, q)] = r1._load(f"eq_single_{o}_{q}.json")
            except FileNotFoundError:
                pass
    e1 = {o: float(r1._load(f"mp_points_{o}.json")["e1"]) for o in (8, 10, 12, 14)}
    try:
        f14 = r1._load("vi_point_14_fine.json")
    except FileNotFoundError:
        f14 = None
    try:
        p14 = r1._load("vi_probe_14_1.json")
    except FileNotFoundError:
        p14 = None
    res = apply(pv, pe, e1, f14, p14)
    with open(os.path.join(OUT, "evi_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    print(json.dumps({k: res[k] for k in res if k not in ("terms_14",)}, indent=1, default=str))


if __name__ == "__main__":
    main()
