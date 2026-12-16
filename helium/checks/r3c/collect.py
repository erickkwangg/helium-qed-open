"""R3c (blind checker): collect the 2³S infinite-mass m alpha^6 terms computed so far into one table.

Run from the repository root:  python helium/checks/r3c/collect.py
Reads helium/checks/r3c/out/eq_single_<omega>_<quad>.json (run_eq.py) and writes
helium/checks/r3c/results_m6.json and prints a table. No published or lead value is read here.

Uncertainty rule (PREREGISTRATION.md section 2, "Estimated"): u = 2 |value(largest basis) -
value(second largest)|, plus the quadrature check |std - fine| at omega = 12 (both bases with
the same wave function), added linearly. The value is the one of the largest basis.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
OMEGAS = [8, 10, 12, 14, 16]
Z = 2.0
LN2 = math.log(2.0)
ZETA3 = 1.2020569031595942853997381615114499907649862923405
C_R1 = 427 / 96 - 2 * LN2
C_R2 = -9 * ZETA3 / (4 * math.pi ** 2) - 2179 / (648 * math.pi ** 2) + 1.5 * LN2 - 10 / 27


def load(omega, quad):
    with open(os.path.join(OUT, f"eq_single_{omega}_{quad}.json")) as fh:
        return json.load(fh)


def quantities(d):
    q1 = d["delta"]["Q1"]
    return {
        "E_Q": d["EQ"],
        "E^(4) (He 2^3S, spin-independent)": d["E4"],
        "Q1 = <4 pi delta(r1)>": q1,
        "E_R1 (He - He+)": Z ** 2 * C_R1 * (q1 / 2 - Z ** 3),
        "E_R2 (He - He+)": Z * C_R2 * (q1 / 2 - Z ** 3),
    }


def main():
    rows = {}
    series = {o: quantities(load(o, "std")) for o in OMEGAS}
    q12f = quantities(load(12, "fine"))
    q12s = series[12]
    for name in series[OMEGAS[-1]]:
        vals = [series[o][name] for o in OMEGAS]
        u_basis = 2 * abs(vals[-1] - vals[-2])
        u_quad = abs(q12f[name] - q12s[name])
        rows[name] = {"value": vals[-1], "u": u_basis + u_quad, "u_basis": u_basis, "u_quad": u_quad,
                      "series": dict(zip(OMEGAS, vals)),
                      "how": "estimate: 2 x change between omega 14 and 16, plus |std - fine| quadrature at omega 12"}
    rows["-E_Dirac(He+ 1s) = Z^6/16"] = {"value": Z ** 6 / 16, "u": 0.0,
                                         "how": "exact (Dirac energy of 1s, order (Z alpha)^6: -Z^6/16)"}
    with open(os.path.join(HERE, "results_m6.json"), "w") as fh:
        json.dump(rows, fh, indent=1)
    for k, v in rows.items():
        print(f"{k:40s} {v['value']:.10f}  u = {v['u']:.2e}")


if __name__ == "__main__":
    main()
