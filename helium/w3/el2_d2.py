#!/usr/bin/env python3
"""W3 step 3 (helium, E_L2): the large-k constants B_2, C_2 and D_2 of P_L2 from first-order expectation
values that the project already has. Run 2 (2026-12-21). Every number is an **estimate**.

Source: YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex): B_2 line 820, C_2 line 834, D_2 lines 843-849 with
X_1 of line 762 and the regularized <1/r1^3> of lines 758-760. In terms of the operators of PYP21 Table 4
(arXiv:2103.01037v2; our values and their u in helium/checks/h5/assemble_h5.json, tasks H3 and H5, each
already compared with Table 4), per electron and then doubled by the exchange symmetry:

    D_2 = 2 { -(Z/4) Q62 - Z [(E/2 - Z^2 (5 - 3 ln 2)/2) Q1 + (3Z - 1)/6 Q3 - Q4/4]
              + Z^2 [E Q11 + Z Q56 + Z Q15 - Q16 - Q21/2 - Q22/2] + (Z/2) Q18 },
    B_2 = -sqrt(2) Z^2 (2 Q1),      C_2 = (Z^3/2) (2 Q1),

    Q1 = <4 pi delta(r1)>, Q3 = <4 pi delta(r1)/r2>, Q4 = <4 pi delta(r1) p2^2>, Q11 = <1/r1^2>,
    Q15 = <1/(r1^2 r2)>, Q16 = <1/(r1^2 r)>, Q18 = <r1.r/(r1^3 r^3)>, Q21 = <p2^2/r1^2>,
    Q22 = <p1 (1/r1^2) p1>, Q56 = <1/r1^3> = lim [<theta(r1 - a)/r1^3> + <4 pi delta(r1)> (gamma + ln a)],
    Q62 = <(1 - 3 x^2)/(r1^3 r)> with x = r1^.r^ and the angles around r1 = 0 integrated first.

How the printed formula was read: (delta^ij/r + r^i r^j/r^3)(3 r1^i r1^j - delta^ij r1^2)/r1^5 = (3 x^2 - 1)/(r r1^3)
= -Q62's kernel (the delta^ij part of K is traceless against the tensor); X_1 = (Z^2/r1^2)(E - V - p2^2/2)
- (1/2) p1 (Z^2/r1^2) p1 holds Z^3/r1^3, read as YPP18's regularized <1/r1^3>, which is Q56's definition
(H5: PYP21r appendix E). `test_d2_one_electron_limit` checks this reading: with the exact 1s values the
bracket gives run 1's exact D_2 = Z^6 (9 - ln(1024 Z^4)) (hydrogen_el.py), in SymPy.

RULE D2 (fixed here, pushed before D_2 of helium is formed; rule R0 of NOTES.md)
- Inputs: the column 'ours' and its u of assemble_h5.json for the state; E and u(E) = 2 |E(18) - E(16)|
  from results_h5_<state>.json (H3's largest bases).
- Value: the formula above. u = sum over the inputs of |coefficient| u(input), added linearly (R1).
  B_2 and C_2 the same way from Q1.
- Then, and only after the value is pushed: compare_el2_constants.py compares D_2 with YPP18 Table 1.
  Disclosure: I am not blind; I saw Table 1's printed D_2 of both states earlier in this run (docstring of
  el2_helium.py). The rule uses none of it, and the inputs were fixed by H3 and H5 before W3 began.

    python helium/w3/el2_d2.py --state 2^3S --out helium/w3/el2_d2_23S.json
"""
import argparse
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
H5 = HERE.parents[0] / "checks" / "h5"
INPUTS = ("Q1", "Q3", "Q4", "Q11", "Q15", "Q16", "Q18", "Q21", "Q22", "Q56", "Q62")


def d2_per_electron(E, Z, q, ln2):
    """The bracket of YPP18's D_2 for electron 1; linear in E-independent q. Works with floats or SymPy."""
    return (-(Z / 4) * q["Q62"]
            - Z * ((E / 2 - Z**2 * (5 - 3 * ln2) / 2) * q["Q1"] + (3 * Z - 1) / 6 * q["Q3"] - q["Q4"] / 4)
            + Z**2 * (E * q["Q11"] + Z * q["Q56"] + Z * q["Q15"] - q["Q16"] - q["Q21"] / 2 - q["Q22"] / 2)
            + (Z / 2) * q["Q18"])


def helium_constants(state, Z=2.0):
    ops = json.loads((H5 / "assemble_h5.json").read_text())[state]["operators"]
    res = json.loads((H5 / f"results_h5_{state.replace('^', '')}.json").read_text())
    energies = {r["omega"]: float(r["E"]) for r in res["runs"]}
    E, uE = energies[18], 2 * abs(energies[18] - energies[16])
    q = {k: ops[k]["ours"] for k in INPUTS}
    u = {k: ops[k]["u"] for k in INPUTS}
    ln2 = math.log(2)
    value = 2 * d2_per_electron(E, Z, q, ln2)
    zero = dict.fromkeys(INPUTS, 0.0)
    coeff = {k: 2 * d2_per_electron(E, Z, dict(zero, **{k: 1.0}), ln2) for k in INPUTS}
    coeff_E = 2 * (-Z * q["Q1"] / 2 + Z**2 * q["Q11"])
    budget = {k: abs(coeff[k]) * u[k] for k in INPUTS}
    budget["E"] = abs(coeff_E) * uE
    out = {"state": state, "label": "estimates; rule D2 of el2_d2.py: YPP18's formulas with our Table 4 values "
                                    "(assemble_h5.json); u = sum of |coefficient| u(input)",
           "E": E, "inputs": {k: {"value": q[k], "u": u[k], "coefficient": coeff[k]} for k in INPUTS},
           "D2": {"value": value, "u": sum(budget.values()), "budget": budget},
           "B2": {"value": -math.sqrt(2) * Z**2 * 2 * q["Q1"], "u": math.sqrt(2) * Z**2 * 2 * u["Q1"]},
           "C2": {"value": Z**3 * q["Q1"], "u": Z**3 * u["Q1"]}}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", default="2^3S")
    ap.add_argument("--out")
    args = ap.parse_args()
    out = helium_constants(args.state)
    print(json.dumps({k: out[k] for k in ("state", "D2", "B2", "C2")}, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
