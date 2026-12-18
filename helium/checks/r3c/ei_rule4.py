"""R3c (blind checker), run 33: rule EI-4 for E_i of PYP16 (arXiv:1610.04060v1, eq. label `Ei`) for helium 2³S (NOTES.md 8cc),
written knowing every point of rules EI-1, EI-2 and EI-3 (8bx, 8bz, 8cb), pushed before any number of its new store was read.

EI-3 found that regrouping the store's sums (1000-point chunks instead of 1500) moves b by 1.4e-12 of max|b| (psi's components
by up to 1.6e-9 relative), 2300 times the difference from EA-5's code path, which shares the per-point values: the stores carry
per-point evaluation noise, and EI-3's G10 (1e-14) assumed they did not. EI-4 measures that noise by two regroupings, EI-3's
(chunk 1000, known) and a new one (chunk 1250, `ei_store.py store 14 union chunk=1250`, started before this rule was pushed):
- re-solves of the 12 union points of the value (ei_rule2.RESOLVE) against each regrouped store, with the columns (b, b1) [G0],
  (b, b1'), (b', b1), (b', b1') (ei_rule3.COLS); for each regrouping r: e_r = max over the three columns of |V_col - V| +
  2 max over the columns of |F10's shift| (F10 stands for the psi-direction points, as in EI-3);
- e_in = |V_swap - V| + max_r e_r (V_swap from EI-2's swap column, union points); u = u(EI-1's formula) + e_in.
- guards: EI-1's G1 to G8 (G2's third clause norm-relative, as EI-2); G0; G10 for each regrouped store, set from EI-3's
  measurement with room: max|b' - b| <= 1e-11 max|b|, psi's components of b' within 1e-8 relative, max|b1' - b1| <= 1e-11
  max|b1|; G9: e_in <= u(EI-1's formula)/4.

  python helium/checks/r3c/ei_rule4.py points   # re-solves against the chunk-1250 store -> out/ei_rule4_points.json
  python helium/checks/r3c/ei_rule4.py apply    # the rule -> out/ei_rule4.json

Every number is an estimate (long-double quadrature on variational wave functions, solved in 320-bit arb).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import ei_rule1 as R1  # noqa: E402
import ei_rule2 as R2  # noqa: E402
import ei_rule3 as R3  # noqa: E402

CHUNKS = (1000, 1250)
G10_NORM = 1e-11
G10_PSI = 1e-8
G9_FRAC = 0.25


def apply(P1, rows2, checks2, regroup, e41):
    """Rule EI-4 (NOTES.md 8cc). P1: EI-1's points; rows2, checks2: EI-2's re-solves and b checks; regroup: chunk ->
    {"rows": name -> {"d": [one value per ei_rule3.COLS]}, "checks": {"b": [norm, psi], "b1": [norm, psi]}} for CHUNKS."""
    miss = [c for c in CHUNKS if c not in regroup] + \
        [f"{k} ({c})" for c in CHUNKS if c in regroup for k in R2.RESOLVE if k not in regroup[c]["rows"]] + \
        [k for k in R2.RESOLVE if k not in rows2]
    out = {"missing": miss}
    if miss or "union" not in checks2:
        out["outcome"] = "no value: a point or a check is missing"
        return out
    g = {}
    g0 = max(abs(regroup[c]["rows"][k]["d"][0] - P1[k][0]) for c in CHUNKS for k in R2.RESOLVE)
    g["G0 re-solve"] = g0 <= R2.G0_MAX
    g["G10 regrouped stores"] = all(regroup[c]["checks"]["b"][0] <= G10_NORM and regroup[c]["checks"]["b"][1] <= G10_PSI
                                    and regroup[c]["checks"]["b1"][0] <= G10_NORM for c in CHUNKS)
    base = dict(P1)
    base["store b rel"] = (checks2["union"][0], 0.0)
    res = R1.apply(base, e41, g2c_max=R2.G2C_NORM)
    out.update({"G0 largest difference": g0, "checks": {c: regroup[c]["checks"] for c in CHUNKS}, "EI-1 formula": res})
    if res.get("outcome") != "value":
        out["guards"] = g
        out["outcome"] = "no value: EI-1's formula on its points: " + res.get("outcome", "")
        return out
    V, u1 = res["V"], res["u"]
    V_swap = R3._formula_v(base, {k: rows2[k] for k in R2.RESOLVE}, 1, e41)
    Vx, e_r = {"swap": V_swap}, {}
    for c in CHUNKS:
        rows = {k: regroup[c]["rows"][k] for k in R2.RESOLVE}
        vs = {R3.COLS[col]: R3._formula_v(base, rows, col, e41) for col in range(1, len(R3.COLS))}
        Vx[c] = vs
        dF10 = max(abs(rows["F10"]["d"][col] - rows["F10"]["d"][0]) for col in range(1, len(R3.COLS)))
        e_r[c] = (float("inf") if any(x is None for x in vs.values())
                  else max(abs(x - V) for x in vs.values()) + 2 * dF10)
    e_in = float("inf") if V_swap is None else abs(V_swap - V) + max(e_r.values())
    g["G9 input error"] = e_in <= G9_FRAC * u1
    out.update({"V variants": Vx, "e_r": e_r, "e_in": e_in, "guards": g, "m*": res["m*"],
                "shifts (b1', b', both)": {c: {k: [regroup[c]["rows"][k]["d"][col] - regroup[c]["rows"][k]["d"][0]
                                                   for col in range(1, len(R3.COLS))] for k in R2.RESOLVE} for c in CHUNKS}})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    out.update({"V": V, "u": u1 + e_in, "u parts": {**res["u parts"], "input error e_in": e_in}, "outcome": "value"})
    return out


def main():
    if sys.argv[1:] == ["points"]:
        R3.points(chunk=1250, out_name="ei_rule4_points.json", rule="EI-4 (NOTES.md 8cc)")
        return
    with open(os.path.join(OUT, "ei_rule1_points.json")) as fh:
        P1 = {k: tuple(v) for k, v in json.load(fh)["points"].items()}
    with open(os.path.join(OUT, "ei_rule2_points.json")) as fh:
        p2 = json.load(fh)
    regroup = {}
    for c, f in ((1000, "ei_rule3_points.json"), (1250, "ei_rule4_points.json")):
        with open(os.path.join(OUT, f)) as fh:
            p = json.load(fh)
        if p["chunk"] != c:
            raise SystemExit(f"{f} is not the chunk-{c} store's")
        regroup[c] = {"rows": p["rows"], "checks": p["checks"]}
    res = apply(P1, p2["rows"], p2["checks"], regroup, R1.load_e41())
    res = {"rule": "EI-4 (NOTES.md 8cc)", **res}
    print(json.dumps(res, indent=1, default=str))
    with open(os.path.join(OUT, "ei_rule4.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
