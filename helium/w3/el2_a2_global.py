#!/usr/bin/env python3
"""W3 step 3 (2^3S, E_L2): A_2 by a second route that converges faster with the basis. Run 2 (2026-12-21).
Every number is an **estimate**.

Why. Rule A2 (el2_helium.py) evaluates A_2 = (1/2) [<p1^4 + p2^4> + cross + K] with <p1^4 + p2^4> as the
integral of (lap_1 psi)^2 + (lap_2 psi)^2, which converges slowly (steps +5.2e-4 and -2.8e-5 from Omega = 6
to 8 to 10), while cross = <(lap_1 + lap_2) psi| d_1.d_2 psi> and K = <d psi|K|d psi> move by 2e-8 and less
from Omega = 8 to 10 (corrected in run 2: the sentence did not say which step; from 6 to 8 they move by
-2.4e-6 and -6.8e-7).
A_2 is subtracted from k P_L2(k) over the whole range of k, so its error is multiplied by the largest k used.

Route. For an eigenstate (p1^2 + p2^2) psi = 2 (E - V) psi, so, as in YPP18's printed A_2 (line 781),

    <p1^4 + p2^4> = 4 <(E - V)^2> - 2 <p1^2 p2^2>,
    <(E - V)^2> = E^2 - 2 E <V> + <V^2>,   <V> = -2 Z Q53 + Q7,
    <V^2> = 2 Z^2 Q11 + 2 Z^2 Q12 - 4 Z Q13 + Q8,     <p1^2 p2^2> = Q27,

with PYP21 Table 4's operators Q53 = <1/r1>, Q7 = <1/r>, Q11 = <1/r1^2>, Q12 = <1/(r1 r2)>, Q13 = <1/(r1 r)>,
Q8 = <1/r^2>, Q27 = <p1^2 p2^2> (our values and u: helium/checks/h5/assemble_h5.json, H3 and H5). The two
routes are equal only for the exact state; their difference measures how far the wave function is from it.
One electron: 4 <(E + Z/r)^2> = 5 Z^4 = <p^4> (tested in SymPy).

RULE A2g (fixed here, pushed before the number is formed; rule R0 of NOTES.md)
- Inputs: 'ours' and u of assemble_h5.json for 2^3S; E as in rule D2 (el2_d2.py); cross and K from the row
  Omega = 10, order 10 of el2_a2_23S.json, each with u = twice its change from Omega = 8 plus its change from
  order 8 (rule A2's recipe, per part).
- Value: A_2 = (1/2) [4 <(E - V)^2> - 2 Q27 + cross + K]. u = sum of |coefficient| u(input), added linearly.
- Reported beside it, not part of the value: the difference from rule A2's A_2. If it exceeds the sum of
  the two u, that is a finding to explain before either is used.
- Then, and only after the value is pushed: compare_el2_constants.py compares it with YPP18 Table 1's A_2.
  Disclosure: not blind; the published A_2 was seen in this run, and rule A2's value has been compared.

    python helium/w3/el2_a2_global.py --out helium/w3/el2_a2_global_23S.json
"""
import argparse
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
H5 = HERE.parents[0] / "checks" / "h5"
INPUTS = ("Q53", "Q7", "Q11", "Q12", "Q13", "Q8", "Q27")


def p4_global(E, Z, q):
    """<p1^4 + p2^4> = 4 <(E - V)^2> - 2 <p1^2 p2^2> from Table 4's operators. Floats or SymPy."""
    v = -2 * Z * q["Q53"] + q["Q7"]
    v2 = 2 * Z**2 * q["Q11"] + 2 * Z**2 * q["Q12"] - 4 * Z * q["Q13"] + q["Q8"]
    return 4 * (E**2 - 2 * E * v + v2) - 2 * q["Q27"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    args = ap.parse_args()
    Z = 2.0
    ops = json.loads((H5 / "assemble_h5.json").read_text())["2^3S"]["operators"]
    res = json.loads((H5 / "results_h5_23S.json").read_text())
    en = {r["omega"]: float(r["E"]) for r in res["runs"]}
    E, uE = en[18], 2 * abs(en[18] - en[16])
    q = {k: ops[k]["ours"] for k in INPUTS}
    u = {k: ops[k]["u"] for k in INPUTS}
    a2 = json.loads((HERE / "el2_a2_23S.json").read_text())
    rows = {(r["omega"], r["order"]): r for r in a2["rows"]}
    part, upart = {}, {}
    for name in ("cross", "K"):
        part[name] = rows[(10, 10)][name]
        upart[name] = 2 * abs(part[name] - rows[(8, 10)][name]) + abs(part[name] - rows[(10, 8)][name])
    p4 = p4_global(E, Z, q)
    value = 0.5 * (p4 + part["cross"] + part["K"])
    zero = dict.fromkeys(INPUTS, 0.0)
    coeff = {k: 0.5 * (p4_global(0.0, Z, dict(zero, **{k: 1.0}))) for k in INPUTS}       # E-independent pieces
    coeff["Q53"] = 0.5 * 4 * (-2 * E) * (-2 * Z)
    coeff["Q7"] = 0.5 * 4 * (-2 * E)
    coeff_E = 0.5 * 4 * (2 * E - 2 * (-2 * Z * q["Q53"] + q["Q7"]))
    budget = {k: abs(coeff[k]) * u[k] for k in INPUTS}
    budget.update({"E": abs(coeff_E) * uE, "cross": 0.5 * upart["cross"], "K": 0.5 * upart["K"]})
    direct = a2["rule"]
    out = {"state": "2^3S", "label": "estimate; rule A2g of el2_a2_global.py: <p1^4 + p2^4> from 4<(E - V)^2> - 2 Q27 with "
                                     "our Table 4 values; u = sum of |coefficient| u(input)",
           "E": E, "inputs": {k: {"value": q[k], "u": u[k], "coefficient": coeff[k]} for k in INPUTS},
           "parts": {"p4_global": p4, "p4_direct": rows[(10, 10)]["p4"], "cross": part["cross"], "K": part["K"]},
           "A2": {"value": value, "u": sum(budget.values()), "budget": budget},
           "against_rule_A2": {"direct": direct["value"], "u_direct": direct["u"], "global_minus_direct": value - direct["value"]}}
    print(json.dumps({k: out[k] for k in ("A2", "parts", "against_rule_A2")}, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
