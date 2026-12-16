"""R3c (blind checker), run 3: the E'_A diagnostic of NOTES.md section 4d, and its criteria C1 to C3.

Reads out/eadef_<basis>_ladder2_ld.json (ea_defect.py on the b files of `run_ea.py ... --with-d`), checks
that each recomputed b equals run 2's stored b (out/b_vectors/), and applies the criteria fixed in
section 4d before the numbers were read. Writes out/ea_diag_run3.json and prints a markdown table.
Nothing here is compared with any published or lead value.

Run from the repository root:  python helium/checks/r3c/ea_diag.py
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
FORMS = ["b", "b + d", "b - D", "b + d - D", "b (delta graded)"]
PREFERENCE = ["b + d - D", "b - D", "b + d", "b"]          # section 4d
POINTS = ["L_6", "L_7", "L_8", "L5_8", "P_9", "P_10"]


def load(point):
    path = os.path.join(OUT, f"eadef_{point}_ladder2_ld.json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        d = json.load(fh)
    E = d["E'_A"]
    rows = {}
    for f in FORMS:
        if f in E:
            noise = max(abs(E[f + " noise0"] - E[f]), abs(E[f + " noise1"] - E[f]))
            rows[f] = (E[f], noise)
    return {"N": d["N"], "rows": rows, "cusp": d["cusp ratio -psi_1/psi at r1 = 0 (Z = 2 if exact)"],
            "<psi|D>": d["<psi|D>"]}


def same_b(point):
    new = os.path.join(HERE, "cache", f"2S3_{point}_ladder2_ld_b.npz")
    old = os.path.join(OUT, "b_vectors", f"2S3_{point}_ladder2_ld_b.npz")
    if not (os.path.exists(new) and os.path.exists(old)):
        return None
    return bool(np.array_equal(np.load(new)["b"], np.load(old)["b"]))


def criteria(data, form):
    try:
        e6, e7, e8, e58 = (data[p]["rows"][form][0] for p in ("L_6", "L_7", "L_8", "L5_8"))
    except (KeyError, TypeError):
        return None
    c1 = abs(e58 - e8) <= abs(e8 - e7)
    c2 = abs(e8 - e7) < 0.5 * abs(e7 - e6)
    c3 = all(data[p]["rows"][form][1] <= 1e-3 for p in ("L_6", "L_7", "L_8", "L5_8"))
    out = {"C1": c1, "C2": c2, "C3 (L points)": c3, "depth step": e58 - e8, "degree steps": [e7 - e6, e8 - e7]}
    if data.get("P_9") and data.get("P_10") and form in data["P_9"]["rows"] and form in data["P_10"]["rows"]:
        out["C3 (P(9), P(10))"] = all(data[p]["rows"][form][1] <= 1e-3 for p in ("P_9", "P_10"))
        out["P(10) - P(9)"] = data["P_10"]["rows"][form][0] - data["P_9"]["rows"][form][0]
    return out


def main():
    data = {p: load(p) for p in POINTS}
    res = {"points": {}, "criteria": {}, "b equals run 2's stored b": {}}
    print("| Basis | N | " + " | ".join(FORMS) + " |")
    print("|---|---|" + "---|" * len(FORMS))
    for p in POINTS:
        if data[p] is None:
            print(f"| {p} | missing |")
            continue
        cells = []
        for f in FORMS:
            v = data[p]["rows"].get(f)
            cells.append("" if v is None else f"{v[0]:.9f} ({v[1]:.0e})")
        print(f"| {p} | {data[p]['N']} | " + " | ".join(cells) + " |")
        res["points"][p] = data[p]
        res["b equals run 2's stored b"][p] = same_b(p)
    print()
    for f in FORMS[:4]:
        c = criteria(data, f)
        res["criteria"][f] = c
        print(f, json.dumps(c))
    passing = [f for f in PREFERENCE if res["criteria"].get(f) and res["criteria"][f]["C1"]
               and res["criteria"][f]["C2"] and res["criteria"][f]["C3 (L points)"]]
    res["forms passing C1 to C3 (L points), in the order of preference"] = passing
    print("passing:", passing)
    print("b equals run 2's stored b:", res["b equals run 2's stored b"])
    with open(os.path.join(OUT, "ea_diag_run3.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
