"""R3c (blind checker), run 4: table and criteria T1 to T3 of NOTES.md 4f for the P(7..10) trial of ea_p06c.py.

Reads out/ea_P_<n>_ladder2_p06c.json (n = 7, 8, 9, 10), prints the table, applies the criteria as written in
4f (fixed before the numbers), and writes out/ea_trial_run4.json. A diagnostic: no value of E'_A is formed.
Run:  python helium/checks/r3c/ea_trial4.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
NS = (7, 8, 9, 10)
FORMS = ("b (P06 form)", "b + bc(gamma=4)", "b + bc(gamma=16)")


def load():
    pts = {}
    for n in NS:
        p = os.path.join(HERE, "out", f"ea_P_{n}_ladder2_p06c.json")
        if os.path.exists(p):
            with open(p) as fh:
                pts[n] = json.load(fh)
    return pts


def criteria(pts):
    out = {"points": sorted(pts), "forms": {}}
    for form in FORMS:
        E = {n: pts[n]["E'_A"][form] for n in pts}
        noise = {n: max(abs(pts[n]["E'_A"][form + f" noise{j}"] - E[n]) for j in range(2)) for n in pts}
        res = {"E'_A": E, "largest noise shift": noise}
        res["T1"] = all(v <= 1e-6 for v in noise.values()) and len(pts) == len(NS)
        if len(pts) == len(NS):
            s = {n: E[n] - E[n - 1] for n in NS[1:]}
            res["steps s_n"] = s
            res["T2"] = abs(s[10]) < abs(s[9]) < abs(s[8]) and abs(s[10]) <= 1e-3
            if form != FORMS[0]:
                dg = abs(pts[10]["E'_A"][FORMS[1]] - pts[10]["E'_A"][FORMS[2]])
                res["|E(gamma=4) - E(gamma=16)| at P(10)"] = dg
                res["T3"] = dg <= abs(s[10])
        out["forms"][form] = res
    passing = [f for f, r in out["forms"].items() if r.get("T1") and r.get("T2") and r.get("T3", True)]
    out["forms passing T1 to T3"] = passing
    return out


def main():
    pts = load()
    res = criteria(pts)
    print("n  N   " + "  ".join(f"{f:>22s}" for f in FORMS))
    for n in sorted(pts):
        print(n, pts[n]["N"], "  ".join(f"{pts[n]['E' + chr(39) + '_A'][f]:22.12f}" for f in FORMS))
    for f, r in res["forms"].items():
        print(f, {k: v for k, v in r.items() if k not in ("E'_A",)})
    print("passing:", res["forms passing T1 to T3"])
    with open(os.path.join(HERE, "out", "ea_trial_run4.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
