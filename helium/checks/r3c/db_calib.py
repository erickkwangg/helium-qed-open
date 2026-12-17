"""R3c (blind checker), run 25: the diagnostic of dd_calib.py (NOTES.md 8bb) for D_B, the p1.p2 part of E_ii (rules DX-1, DX-2;
NOTES.md 8ax, 8ay), outside any rule and written after their outcomes. Rule EB-1's points at psi = S(14) on the plain P-even
ladder (run_ebc.ladder_basis(n, +1, DEEP), n = 6 to 10, the stores DX-1 used) carry the plain E_B (without chi_s'), whose limit is
rule EB-2's E_B; rule EB-2's points add the plain value at n = 11. With kappa = t_n(D_B) / t_n(E_B plain), the D_B each kappa
implies is F_D(14; n) + kappa (E_B(EB-2) - F_E(14; n)). Not a value: no rule fixed it beforehand.

Run from the repository root:  python helium/checks/r3c/db_calib.py     (-> out/db_calib_run25.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")


def _j(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def main():
    eb1 = _j("eb_rule1_points_14.json")["points"]
    eb2p = _j("eb_rule2_points.json")["points"]
    EB = _j("eb_rule2.json")["V"]
    dx = _j("dx_rule1_points_B.json")["points"]
    dd2 = _j("dx_rule2.json")
    E = {n: eb1[f"F14_n{n}"][2] for n in range(6, 11)}
    E11_check = eb2p["n10_r1"][2]
    E[11] = eb2p["n11_r1"][2]
    D = {n: dx[f"F14_n{n}"][0] for n in range(6, 11)}
    D[11] = dx["C11"][0]
    rows = {}
    for n in range(7, 12):
        tD, tE = D[n] - D[n - 1], E[n] - E[n - 1]
        kappa = tD / tE
        rows[str(n)] = {"t_D": tD, "t_E plain": tE, "kappa": kappa, "E_B(EB-2) - F_E": EB - E[n],
                        "(E_B - F_E)/t_E": (EB - E[n]) / tE, "D_B implied": D[n] + kappa * (EB - E[n])}
    out = {"what": "diagnostic outside any rule (NOTES.md 8bc); not a value", "E_B (EB-2)": EB,
           "plain E_B at n = 10: EB-1 point and EB-2 point (must agree)": [E[10], E11_check],
           "D_B by DX-2 (V, u)": [dd2["D_B"].get("value"), dd2["D_B"].get("u")], "rows": rows}
    print(json.dumps(out, indent=1))
    with open(os.path.join(OUT, "db_calib_run25.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
