"""R3c (blind checker), run 25: a diagnostic outside any rule (NOTES.md 8bb), written after rule DD-1's outcome was read. The plain
E_D of DD-1's points (the same basis, without coalescence functions) has a known limit, rule ED-2's E_D. If the plain-basis error
of E_D(lambda) is A(lambda) f(Omega) at large Omega (one coalescence structure), the error of D_D is (A'/A) times E_D's, and
kappa = t_Omega(D_D) / t_Omega(E_D) tends to A'/A. This prints kappa and the D_D that each kappa implies,
F_D(14; Omega) + kappa (E_D(ED-2) - F_E(14; Omega)). Not a value: no rule fixed it beforehand.

Run from the repository root:  python helium/checks/r3c/dd_calib.py     (-> out/dd_calib_run25.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")


def main():
    with open(os.path.join(OUT, "dd_rule1_points_14.json")) as fh:
        P = json.load(fh)["points"]
    with open(os.path.join(OUT, "ed_rule2.json")) as fh:
        ED = json.load(fh)["V"]
    with open(os.path.join(OUT, "dd_rule1.json")) as fh:
        dd = json.load(fh)
    D = {o: P[f"F14_O{o}"][0] for o in range(4, 12)}
    E = {o: P[f"F14_O{o}"][2] for o in range(4, 12)}
    rows = {}
    for o in range(5, 12):
        tD, tE = D[o] - D[o - 1], E[o] - E[o - 1]
        kappa = tD / tE
        rows[o] = {"t_D": tD, "t_E": tE, "ratio t_D": tD / (D[o - 1] - D[o - 2]) if o > 5 else None,
                   "ratio t_E": tE / (E[o - 1] - E[o - 2]) if o > 5 else None, "kappa": kappa,
                   "E_D(ED-2) - F_E": ED - E[o], "(E_D - F_E)/t_E": (ED - E[o]) / tE,
                   "D_D implied": D[o] + kappa * (ED - E[o])}
    out = {"what": "diagnostic outside any rule (NOTES.md 8bb); not a value", "E_D (ED-2)": ED,
           "DD-1 V, u": [dd["V"], dd["u"]], "rows": {str(k): v for k, v in rows.items()}}
    print(json.dumps(out, indent=1))
    with open(os.path.join(OUT, "dd_calib_run25.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
