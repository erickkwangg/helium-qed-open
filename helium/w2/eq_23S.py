#!/usr/bin/env python3
"""Task R3 (W2), run 2: E4 = <H^(4)> (the m alpha^4 row) and E_Q (the first-order m alpha^6 row)
of helium 2^3S from this project's own expectation values.

    python helium/w2/eq_23S.py --orbit-orbit FILE [FILE ...]   # writes eq_23S.json (+ orbit_orbit_23S.json)

Inputs, all our own numbers (no published value enters):
- Q1, Q3, Q6T, Q7 (exact reductions) and Q9, Q18, Q25 (quadrature): helium/checks/h3/results_23S.json;
- Q4, Q8, Q11 to Q17, Q19 to Q24, Q26 to Q30 (quadrature): helium/checks/h5/results_h5_23S.json;
- the orbit-orbit expectation value: orbit_orbit.py (this run), gathered in orbit_orbit_23S.json;
- the energy E of the same basis.
Formulas: w2_formulas.e4_triplet_s and w2_formulas.eq_first_order (P06 eq. (8); its transcription
is checked on the published P-state tables by check_eq_formula.py). For a triplet Q2 = Q5 = Q6 = 0.
Each basis size Omega gives one row; the value is the largest basis, and u is twice the change
between the two largest bases (PREREGISTRATION.md section 2) plus the change with the quadrature
order of the orbit-orbit term. All values are **estimates**. H3 and H5 compared their operator
values with PYP21 Table 4 before registration (exploratory); E4 and E_Q themselves had not been
compared with any published value when this file was first committed.
"""

import argparse
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w2_formulas as fm  # noqa: E402

CHECKS = HERE.parents[0] / "checks"
DIGITS = 25
H3_EXACT = ("Q1", "Q3", "Q6T", "Q7")
H3_QUAD = ("Q9", "Q18", "Q25")
H5_QUAD = ("Q4", "Q8", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q19", "Q20", "Q21", "Q22", "Q23", "Q24",
           "Q26", "Q27", "Q28", "Q29", "Q30")


def operator_values(omega):
    h3 = next(r for r in json.loads((CHECKS / "h3" / "results_23S.json").read_text())["runs"] if r["omega"] == omega)
    h5 = next(r for r in json.loads((CHECKS / "h5" / "results_h5_23S.json").read_text())["runs"] if r["omega"] == omega)
    assert h3["exact"]["E"] == h5["E"]
    Q = {k: sp.Float(h3["exact"][k], DIGITS) for k in H3_EXACT}
    Q.update({k: sp.Float(repr(h3["quadrature"][k]), 17) for k in H3_QUAD})
    Q.update({k: sp.Float(repr(h5["values"][k]), 17) for k in H5_QUAD})
    Q.update({k: sp.Integer(0) for k in ("Q2", "Q5", "Q6")})
    assert set(Q) == set(fm.EQ_OPERATORS)
    return Q, sp.Float(h3["exact"]["E"], DIGITS)


def row(omega, orbit):
    Q, E = operator_values(omega)
    n_keys = sorted(orbit["quadrature"], key=int)
    oo = sp.Float(repr(orbit["quadrature"][n_keys[0]]["orbit_orbit"]), 17)
    e4 = fm.e4_triplet_s(Q, E, oo, charge=2)
    eq = fm.eq_first_order(Q, E, e4, sigma=1, charge=2)
    out = {"omega": omega, "N": orbit["N"], "E": str(E), "orbit_orbit": str(oo),
           "E4": str(sp.N(e4, 17)), "E_Q": str(sp.N(eq, 17))}
    if len(n_keys) > 1:
        oo2 = sp.Float(repr(orbit["quadrature"][n_keys[-1]]["orbit_orbit"]), 17)
        out["orbit_orbit_higher_order"] = str(oo2)
    # our own check of the new quadrature: the same kernel times 1/r1 is H5's Q24
    out["Q24_check_minus_H5"] = float(sp.Float(repr(orbit["quadrature"][n_keys[0]]["Q24_check"]), 17) - Q["Q24"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orbit-orbit", nargs="*", default=[])
    args = ap.parse_args()
    store = HERE / "orbit_orbit_23S.json"
    orbit = json.loads(store.read_text())["runs"] if store.exists() else {}
    for path in args.orbit_orbit:
        r = json.loads(pathlib.Path(path).read_text())
        orbit[str(r["omega"])] = r
    store.write_text(json.dumps({"label": "orbit-orbit expectation value of 2^3S (orbit_orbit.py); estimates",
                                 "runs": {k: orbit[k] for k in sorted(orbit, key=int)}}, indent=1) + "\n")
    rows = [row(int(k), orbit[k]) for k in sorted(orbit, key=int)]
    last, prev = rows[-1], rows[-2]
    u = {}
    for key in ("E4", "E_Q", "orbit_orbit"):
        u[key] = 2 * abs(sp.Float(last[key], 17) - sp.Float(prev[key], 17))
    quad = max((abs(sp.Float(r["orbit_orbit_higher_order"], 17) - sp.Float(r["orbit_orbit"], 17))
                for r in rows if "orbit_orbit_higher_order" in r), default=sp.Integer(0))
    Q, E = operator_values(rows[-1]["omega"])
    dq = sp.Symbol("oo")
    slope_e4 = sp.diff(fm.e4_triplet_s(Q, E, dq, charge=2), dq)
    e4s = sp.Symbol("e4")
    slope_eq = sp.diff(fm.eq_first_order(Q, E, e4s, sigma=1, charge=2), e4s) * slope_e4
    u["orbit_orbit"] += quad
    u["E4"] += abs(slope_e4) * quad
    u["E_Q"] += abs(slope_eq) * quad
    # the m alpha^4 row as the reference prints it: ionization energy (helium minus He+(1s)) in MHz
    mhz4 = sp.N(fm.mhz_per_unit(4), 20)
    e4_ion_mhz = (sp.Float(last["E4"], 17) - fm.dirac_1s_coefficient(4).subs(fm.Z, 2)) * mhz4
    last["E4_ion_MHz"] = str(sp.N(e4_ion_mhz, 17))
    u["E4_ion_MHz"] = u["E4"] * mhz4
    result = {"state": "2^3S",
              "label": "estimates; u = twice the change between the two largest bases + quadrature-order change of the orbit-orbit term",
              "rows": rows, "values": {k: last[k] for k in ("E4", "E4_ion_MHz", "E_Q", "orbit_orbit")},
              "u": {k: str(sp.N(v, 3)) for k, v in u.items()},
              "dE_Q_dE4": str(sp.N(sp.diff(fm.eq_first_order(Q, E, e4s, sigma=1, charge=2), e4s), 12))}
    (HERE / "eq_23S.json").write_text(json.dumps(result, indent=1) + "\n")
    for r in rows:
        print(r["omega"], r["N"], r["orbit_orbit"], r["E4"], r["E_Q"], f"{r['Q24_check_minus_H5']:+.1e}")
    print(json.dumps({"values": result["values"], "u": result["u"]}, indent=1))


if __name__ == "__main__":
    main()
