"""R3c (blind checker), run 23: rule EVI-1 for E_vi of helium 2³S (NOTES.md 8ao), applied as written. Own code.

    python helium/checks/r3c/evi_rule1.py      (-> out/evi_rule1.json)

E_vi = PYP16 eq. label `Evi` (arXiv:1610.04060v1), pyp16_ev.EVI_CONST + sum_i pyp16_ev.EVI[i] <Q_i> at Z = 2, units m alpha^6 per
unit m/M (the atom's level; no He+ part). Inputs per point (OMEGA, QUAD): E = the cached state's energy; E^(4) = run 1's value
for the same state and quadrature (out/eq_single_OMEGA_QUAD.json, key E4); delta_M E = -E + <Q33>; delta_M E^(4) = rule MR4-3's
value (NOTES.md 8j); <Q_i> of the 16 operators shared with E_Q from run 1's file (3D values over the quadrature norm, delta
terms over the exact norm), <Q31> .. <Q50> from out/vi_point_OMEGA_QUAD.json (evi_point.py). Every number is an estimate.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import pyp16_ev  # noqa: E402

DME4, U_DME4 = 0.089185213, 1.0e-6     # rule MR4-3 (NOTES.md 8j): E^(4,1)(2³S) = delta_M E^(4), and its u
OLD = (1, 3, 7, 8, 11, 12, 13, 14, 15, 16, 17, 21, 22, 24, 27, 28)
DELTA_KEYS = ("Q1", "Q3", "Q4", "Q6p")
BYPARTS = {32: "bp32", 34: "bp34", 35: "bp35", 36: "bp36", 37: "bp37", 38: "bp38", 39: "bp39", 47: "bp47", 48: "bp48",
           49: "bp49"}
STD = (8, 10, 12, 14, 16)
FINE = (8, 12)


def _load(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def qvalues(vi, eq):
    Q = {}
    for i in OLD:
        key = pyp16_ev.EQ_KEY[i]
        Q[i] = eq["delta"][key] if key in DELTA_KEYS else eq["values"][key]
    Q[31] = vi["line"]["Q31"]
    for i in range(32, 51):
        Q[i] = vi["values"][f"Q{i}"]
    return Q


def evi(E, E4, dME, dME4, Q, Zv=2):
    sub = {pyp16_ev.Z: Zv, pyp16_ev.E: E, pyp16_ev.E4: E4, pyp16_ev.dME: dME, pyp16_ev.dME4: dME4}
    const = float(pyp16_ev.EVI_CONST.subs(sub))
    coef = {i: float(c.subs(sub)) for i, c in pyp16_ev.EVI.items()}
    terms = {i: coef[i] * Q[i] for i in coef}
    return const + sum(terms.values()), const, coef, terms


def at_point(vi, eq, dME4=DME4, override=None):
    E = float(vi["E_cache"])
    Q = qvalues(vi, eq)
    if override:
        Q.update(override)
    val, const, coef, terms = evi(E, eq["E4"], -E + Q[33], dME4, Q)
    return {"E_vi": val, "E": E, "E4": eq["E4"], "dME": -E + Q[33], "const": const, "coef": coef, "terms": terms, "Q": Q}


def byparts_shift(vi, eq):
    """sum_i |c_i| |<Q_i> - <Q_i>_bp| over the by-parts forms (Q36 with its boundary term) and Q31's form B."""
    base = at_point(vi, eq)
    tot = 0.0
    parts = {}
    for i, k in BYPARTS.items():
        alt = vi["values"][k] + (vi["line"]["B36"] if i == 36 else 0.0)
        parts[i] = abs(base["coef"][i]) * abs(base["Q"][i] - alt)
        tot += parts[i]
    parts[31] = abs(base["coef"][31]) * abs(vi["line"]["Q31"] - vi["line"]["Q31_formB"])
    tot += parts[31]
    return tot, parts


def apply(points_vi, points_eq, mp_e1):
    """points_*: dict (omega, quad) -> loaded json; mp_e1: omega -> exact <p1.p2> (run 17). Returns the rule's outcome."""
    need = [(o, "std") for o in STD] + [(o, "fine") for o in FINE]
    missing = [p for p in need if p not in points_vi or p not in points_eq]
    res = {"rule": "EVI-1", "missing": missing}
    if missing:
        res["value"] = None
        return res
    V = {p: at_point(points_vi[p], points_eq[p]) for p in need}
    v = {p: V[p]["E_vi"] for p in need}
    s10, s12, s14 = (abs(v[(o, "std")] - v[(o - 2, "std")]) for o in (10, 12, 14))
    quadd = max(abs(v[(o, "fine")] - v[(o, "std")]) for o in FINE)
    c_dme4 = points_eq[(14, "std")]["values"]["1/r"] / 2
    u = 2 * s14 + quadd + abs(c_dme4) * U_DME4
    bp_tot, bp_parts = byparts_shift(points_vi[(14, "std")], points_eq[(14, "std")])
    g = {
        "G0": all(abs(float(points_vi[p]["E_cache"]) - points_eq[p]["E"]) <= 1e-13 for p in need),
        "G1": s10 > s12 > s14,
        "G2": all(abs(points_vi[(o, "std")]["values"]["Q33"] - mp_e1[o]) <= 1e-9 for o in (8, 10, 12, 14)),
        "G3": all(abs(points_vi[p]["line"]["Q31"] - points_vi[p]["line"]["Q31_formB"])
                  <= 1e-9 * abs(points_vi[p]["line"]["Q31"]) for p in need),
        "G4": bp_tot <= u / 2,
        "G5": abs(v[(16, "std")] - v[(14, "std")]) <= u / 2,
        "G6": all(abs(points_vi[(o, "std")]["norm_quad_over_exact"] - 1) <= 1e-10 for o in (8, 10, 12, 14)),
    }
    res.update({
        "E_vi": {f"{o}_{q}": v[(o, q)] for (o, q) in need},
        "steps": {"10": s10, "12": s12, "14": s14},
        "fine_minus_std": {str(o): v[(o, "fine")] - v[(o, "std")] for o in FINE},
        "dME4_term_u": abs(c_dme4) * U_DME4,
        "byparts_shift_14": bp_tot, "byparts_parts_14": {str(i): x for i, x in bp_parts.items()},
        "omega16_minus_14": v[(16, "std")] - v[(14, "std")],
        "Q33_minus_exact": {str(o): points_vi[(o, "std")]["values"]["Q33"] - mp_e1[o] for o in (8, 10, 12, 14)},
        "u": u, "guards": g,
        "terms_14": {str(i): t for i, t in V[(14, "std")]["terms"].items()},
        "const_14": V[(14, "std")]["const"], "dME_14": V[(14, "std")]["dME"],
    })
    res["value"] = v[(14, "std")] if all(g.values()) else None
    return res


def main():
    pv, pe = {}, {}
    for o in STD:
        for q in ("std", "fine"):
            if q == "fine" and o not in FINE:
                continue
            try:
                pv[(o, q)] = _load(f"vi_point_{o}_{q}.json")
                pe[(o, q)] = _load(f"eq_single_{o}_{q}.json")
            except FileNotFoundError:
                pass
    e1 = {o: float(_load(f"mp_points_{o}.json")["e1"]) for o in (8, 10, 12, 14)}
    res = apply(pv, pe, e1)
    with open(os.path.join(OUT, "evi_rule1.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({k: res[k] for k in res if k not in ("terms_14", "byparts_parts_14")}, indent=1))


if __name__ == "__main__":
    main()
