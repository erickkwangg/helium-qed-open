"""R3c (blind checker), run 4: tables and criteria of NOTES.md 4f (T1 to T3) and 4g (U1 to U3).

Reads out/ea_P_<n>_ladder2_p06c.json (n = 7, 8, 9, 10; the trial of 4f) and out/easep_single_<m>_R<n>_ladder2.json
(the separate-bases points of 4g), prints markdown tables, applies the criteria as written (fixed before the
numbers), and writes out/ea_trial_run4.json. A diagnostic: no value of E'_A is formed.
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


SEP = ((10, 8), (10, 10), (8, 10))


def sep_criteria():
    pts = {}
    for m, n in SEP:
        p = os.path.join(HERE, "out", f"easep_single_{m}_R{n}_ladder2.json")
        if os.path.exists(p):
            with open(p) as fh:
                pts[(m, n)] = json.load(fh)
    out = {"points": [list(k) for k in sorted(pts)], "forms": {}}
    for form in FORMS:
        E = {k: pts[k]["E'_A"][form] for k in pts}
        noise = {k: max(abs(pts[k]["E'_A"][form + f" noise{j}"] - E[k]) for j in range(2)) for k in pts}
        r = {"E'_A": {f"{k[0]},{k[1]}": v for k, v in E.items()},
             "largest noise shift": {f"{k[0]},{k[1]}": v for k, v in noise.items()},
             "U2": all(v <= 1e-6 for v in noise.values()) if pts else None}
        if (10, 8) in E and (10, 10) in E:
            r["E(10,10) - E(10,8)"] = E[(10, 10)] - E[(10, 8)]
            r["U1"] = E[(10, 10)] <= E[(10, 8)]
        if (8, 10) in E and (10, 10) in E:
            r["U3: E(10,10) - E(8,10)"] = E[(10, 10)] - E[(8, 10)]
        out["forms"][form] = r
    print("\n| psi, response | N | " + " | ".join(FORMS) + " |")
    print("|---|---|" + "---|" * len(FORMS))
    for k in sorted(pts):
        print(f"| S({k[0]}), R({k[0]}; {k[1]}) | {pts[k]['N']} | " +
              " | ".join(f"{pts[k]['E' + chr(39) + '_A'][f]:.9f}" for f in FORMS) + " |")
    for f, r in out["forms"].items():
        print(f, {k: v for k, v in r.items() if k != "E'_A"})
    return out


def main():
    pts = load()
    res = criteria(pts)
    print("| n | N | " + " | ".join(FORMS) + " | <psi|h> |")
    print("|---|---|" + "---|" * (len(FORMS) + 1))
    for n in sorted(pts):
        print(f"| P({n}) | {pts[n]['N']} | " + " | ".join(f"{pts[n]['E' + chr(39) + '_A'][f]:.9f}" for f in FORMS)
              + f" | {pts[n]['<psi|h> (first order, P06 form)']:.9f} |")
    print("n  N   " + "  ".join(f"{f:>22s}" for f in FORMS))
    for n in sorted(pts):
        print(n, pts[n]["N"], "  ".join(f"{pts[n]['E' + chr(39) + '_A'][f]:22.12f}" for f in FORMS))
    for f, r in res["forms"].items():
        print(f, {k: v for k, v in r.items() if k not in ("E'_A",)})
    print("passing:", res["forms passing T1 to T3"])
    res["separate bases (4g)"] = sep_criteria()
    with open(os.path.join(HERE, "out", "ea_trial_run4.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
