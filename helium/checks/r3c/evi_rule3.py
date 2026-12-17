"""R3c (blind checker), run 23: rule EVI-3 for E_vi of helium 2³S (NOTES.md 8ar), applied as written. Own code.

    python helium/checks/r3c/evi_rule3.py      (-> out/evi_rule3.json)

EVI-3 = EVI-2 (evi_rule2.py, NOTES.md 8ap), written knowing every EVI-1 and EVI-2 point, with:
- G3: at every point (std, fine, the probes, Omega = 16), the effect of Q31's form difference on E_vi, |c_31| |A - B| <= u/10;
  and, as a code check where rounding is below it, |A - B| <= 1e-9 |A| at the unprobed points with Omega <= 12.
- Two new points, unseen by any rule: `evi_point.py probe 14 2` and `evi_point.py probe 12 1`. G7: each probe at Omega = 14
  (seeds 1, 2) moves E_vi(14) by at most u0/10; G9: the probe at Omega = 12 moves E_vi(12) by at most u0/10 (u0 = EVI-1's u).
- u = 2|E_vi(14) - E_vi(12)| + max(|fine - std| at 8, 12; |fine* - std| at 14) + max |probe shift at 14| + (<Q7>/2) 1.0e-6.
Everything else as EVI-2.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import evi_rule1 as r1  # noqa: E402


def apply(points_vi, points_eq, mp_e1, fine14, probes14, probe12):
    """probes14: dict seed -> point (seeds 1 and 2 needed); probe12: the Omega = 12 probe (seed 1)."""
    res1 = r1.apply(points_vi, points_eq, mp_e1)
    res = {"rule": "EVI-3", "missing": list(res1["missing"])}
    if fine14 is None:
        res["missing"].append("14 fine")
    for s in (1, 2):
        if probes14.get(s) is None:
            res["missing"].append(f"probe 14 {s}")
    if probe12 is None:
        res["missing"].append("probe 12 1")
    if res["missing"]:
        res["value"] = None
        return res
    eq14, eq12 = points_eq[(14, "std")], points_eq[(12, "std")]
    v = res1["E_vi"]
    v14, v12 = v["14_std"], v["12_std"]
    v14f = r1.at_point(fine14, eq14)["E_vi"]
    sh14 = {s: r1.at_point(probes14[s], eq14)["E_vi"] - v14 for s in (1, 2)}
    sh12 = r1.at_point(probe12, eq12)["E_vi"] - v12
    u0 = res1["u"]
    quadd = max(max(abs(x) for x in res1["fine_minus_std"].values()), abs(v14f - v14))
    u = 2 * res1["steps"]["14"] + quadd + max(abs(x) for x in sh14.values()) + res1["dME4_term_u"]
    c31 = abs(r1.at_point(points_vi[(14, "std")], eq14)["coef"][31])
    lines = {f"{o}_{q}": points_vi[(o, q)]["line"] for (o, q) in points_vi}
    lines.update({"14_fine_new": fine14["line"], "probe14_1": probes14[1]["line"], "probe14_2": probes14[2]["line"],
                  "probe12_1": probe12["line"]})
    eff = {k: c31 * abs(l["Q31"] - l["Q31_formB"]) for k, l in lines.items()}
    rel_unprobed = {k: abs(lines[k]["Q31"] - lines[k]["Q31_formB"]) / abs(lines[k]["Q31"])
                    for k in ("8_std", "10_std", "12_std", "8_fine", "12_fine")}
    g = dict(res1["guards"])
    g["G3"] = all(x <= u / 10 for x in eff.values()) and all(x <= 1e-9 for x in rel_unprobed.values())
    g["G4"] = res1["byparts_shift_14"] <= u / 2
    g["G5"] = abs(res1["omega16_minus_14"]) <= u / 2
    g["G7"] = all(abs(x) <= u0 / 10 for x in sh14.values())
    g["G8"] = abs(v14f - v14) <= u0 / 10
    g["G9"] = abs(sh12) <= u0 / 10
    for k in ("E_vi", "steps", "fine_minus_std", "dME4_term_u", "byparts_shift_14", "omega16_minus_14", "Q33_minus_exact",
              "const_14", "dME_14", "terms_14"):
        res[k] = res1[k]
    res.update({"u0_evi1": u0, "E_vi_14_fine_star": v14f, "fine_star_minus_std_14": v14f - v14,
                "probe_shifts_14": {str(s): x for s, x in sh14.items()}, "probe_shift_12": sh12,
                "Q31_effect": eff, "Q31_rel_unprobed": rel_unprobed, "u": u, "guards": g})
    res["value"] = v14 if all(g.values()) else None
    return res


def _opt(name):
    try:
        return r1._load(name)
    except FileNotFoundError:
        return None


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
    res = apply(pv, pe, e1, _opt("vi_point_14_fine.json"),
                {1: _opt("vi_probe_14_1.json"), 2: _opt("vi_probe_14_2.json")}, _opt("vi_probe_12_1.json"))
    with open(os.path.join(OUT, "evi_rule3.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    print(json.dumps({k: res[k] for k in res if k not in ("terms_14",)}, indent=1, default=str))


if __name__ == "__main__":
    main()
