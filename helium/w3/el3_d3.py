#!/usr/bin/env python3
"""W3 step 3 (helium, E_L3): the large-k constants B_3, C_3 and D_3 of P_L3 from first-order expectation values
that the project already has. Run 5 (2026-12-21). Every number is an **estimate**.

Source: YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex; SHA-256 of the e-print 970ec38b...14e76d, fetched again in
run 5): B_3 line 1084, C_3 line 1088, the final D_3 lines 1107-1116 with X_1 of line 764, the regularized
<1/r1^3> of lines 759-762 and the remark on p1 4 pi delta(r1) p1 (lines 1119-1122: only the L = 0 part). In terms
of the operators of PYP21 Table 4 (arXiv:2103.01037v2; our values and their u in
helium/checks/h5/assemble_h5.json, tasks H3 and H5, each already compared with Table 4):

    D_3 = (1/5) { -3 Q6T + 16 Q10
                  + 2 [ 2 Z Q62 - 20 X_1 + (3/4) Z Q51 - 14 Z Q18
                        + (7E/2 - 83 Z^2/4 + 10 Z^2 ln 2) Z Q1 + (7Z/2 - 23/6) Z Q3 - (7/4) Z Q4 ] },
    X_1 = Z^2 [E Q11 + Z Q56 + Z Q15 - Q16 - Q21/2 - Q22/2]             (as in rule D2, el2_d2.py),
    B_3 = 2 sqrt(2) Z^2 (2 Q1),      C_3 = -2 Z^3 (2 Q1),

    Q6T = <4 pi p delta(r) p> with p = (p1 - p2)/2, Q10 = <1/r^4> (finite for a triplet state),
    Q51 = <4 pi p1 delta(r1) p1> with the L = 0 rule (H5, C4a), Q62 = <(1 - 3 x^2)/(r1^3 r)> with x = r1^.r^,
    and Q1, Q3, Q4, Q11, Q15, Q16, Q18, Q21, Q22, Q56 as in el2_d2.py. The factor 2 is the term (1 <-> 2).

How the printed formula was read: 2 Z (delta^ij/r1^3 - 3 r1^i r1^j/r1^5) r^i r^j/r^3 = 2 Z (1 - 3 x^2)/(r1^3 r),
which is 2 Z times Q62's kernel; p = (p1 - p2)/2 (line 1023), so the first term is -3 Q6T; 16/r^4 is 16 Q10 and
is not doubled; (7Z/2)(1/r2) - (23/6)(1/r2) times 4 pi Z delta(r1) is (7Z/2 - 23/6) Z Q3. The test
`test_d3_one_electron_limit` (tests/test_w3_el3_d3.py) checks this reading where one electron can: with the exact
1s values the formula gives run 1's exact D_3 = Z^6 (24 ln 2 + 16 ln Z - 10) (hydrogen_el.py), in SymPy. The
two-electron terms (Q6T, Q10, Q62, Q18, Q3, Q4) are not tested by that limit; check C5 on the response will.

RULE D3 (fixed here, pushed before D_3 of helium is formed; rule R0 of NOTES.md; the recipe is rule D2's)
- Inputs: the column 'ours' and its u of assemble_h5.json for the state; E and u(E) = 2 |E(18) - E(16)|
  from results_h5_<state>.json (H3's largest bases).
- Value: the formula above. u = sum over the inputs of |coefficient| u(input), added linearly (R1).
  B_3 and C_3 the same way from Q1.
- Then, and only after the values are pushed: compare_el3_constants.py compares D_3 of 2^3S and 2^3P with YPP18
  Table 1. B_3 and C_3 have no row there.
  What I knew: I am not blind in general (run 2's lead saw Table 1's lines for A_2, D_2, E_L2). In this run I
  have not seen Table 1's D_3 of either state: I read the paper's source only at lines 289-345 and 730-765 and
  856-1125 (text and formulas), and listed the target records' locations with their values hidden. Q63 of our
  Table 4 values disagrees with the paper's (H3); it does not enter D_3.

    python helium/w3/el3_d3.py --state 2^3S --out helium/w3/el3_d3_23S.json
"""
import argparse
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
H5 = HERE.parents[0] / "checks" / "h5"
INPUTS = ("Q1", "Q3", "Q4", "Q6T", "Q10", "Q11", "Q15", "Q16", "Q18", "Q21", "Q22", "Q51", "Q56", "Q62")


def x1(E, Z, q):
    """<X_1> of YPP18 line 762 for electron 1, in Table 4's operators (the bracket of rule D2)."""
    return Z**2 * (E * q["Q11"] + Z * q["Q56"] + Z * q["Q15"] - q["Q16"] - q["Q21"] / 2 - q["Q22"] / 2)


def d3(E, Z, q, ln2):
    """YPP18's final D_3 (both electrons). Linear in q. Works with floats or SymPy."""
    per = (2 * Z * q["Q62"] - 20 * x1(E, Z, q) + (3 * Z / 4) * q["Q51"] - 14 * Z * q["Q18"]
           + (7 * E / 2 - 83 * Z**2 / 4 + 10 * Z**2 * ln2) * Z * q["Q1"]
           + (21 * Z - 23) * Z * q["Q3"] / 6 - (7 * Z / 4) * q["Q4"])          # 7Z/2 - 23/6 = (21 Z - 23)/6
    return (-3 * q["Q6T"] + 16 * q["Q10"] + 2 * per) / 5


def helium_constants(state, Z=2.0):
    ops = json.loads((H5 / "assemble_h5.json").read_text())[state]["operators"]
    res = json.loads((H5 / f"results_h5_{state.replace('^', '')}.json").read_text())
    energies = {r["omega"]: float(r["E"]) for r in res["runs"]}
    E, uE = energies[18], 2 * abs(energies[18] - energies[16])
    q = {k: ops[k]["ours"] for k in INPUTS}
    u = {k: ops[k]["u"] for k in INPUTS}
    ln2 = math.log(2)
    value = d3(E, Z, q, ln2)
    zero = dict.fromkeys(INPUTS, 0.0)
    coeff = {k: d3(E, Z, dict(zero, **{k: 1.0}), ln2) for k in INPUTS}
    coeff_E = (2 / 5) * (-20 * Z**2 * q["Q11"] + (7 / 2) * Z * q["Q1"])
    budget = {k: abs(coeff[k]) * u[k] for k in INPUTS}
    budget["E"] = abs(coeff_E) * uE
    return {"state": state, "label": "estimates; rule D3 of el3_d3.py: YPP18's formulas with our Table 4 values "
                                     "(assemble_h5.json); u = sum of |coefficient| u(input)",
            "E": E, "inputs": {k: {"value": q[k], "u": u[k], "coefficient": coeff[k]} for k in INPUTS},
            "D3": {"value": value, "u": sum(budget.values()), "budget": budget},
            "B3": {"value": 2 * math.sqrt(2) * Z**2 * 2 * q["Q1"], "u": 2 * math.sqrt(2) * Z**2 * 2 * u["Q1"]},
            "C3": {"value": -2 * Z**3 * 2 * q["Q1"], "u": 2 * Z**3 * 2 * u["Q1"]}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", default="2^3S")
    ap.add_argument("--out")
    args = ap.parse_args()
    out = helium_constants(args.state)
    print(json.dumps({k: out[k] for k in ("state", "D3", "B3", "C3")}, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
